//! Continuum solvation models (`C-PCM`, `IEF-PCM`, `COSMO`) using Lange-Herbert
//! Switching/Gaussian (SwiG) surface tessellation and apparent surface charges.

pub mod smd;

use std::f64::consts::PI;

use basis_sets::BasisSet;
use dft_core::lebedev_sphere;
use linear_algebra::Matrix64;
use molecular_integrals::{boys_array, compute_gaussian_charge_potentials};
use molecule_model::Molecule;
use quantum_types::constants::ANGSTROM_TO_BOHR;
use quantum_types::{EngineError, ExternalPotential, Result};
use serde::{Deserialize, Serialize};

pub use smd::{
    SmdNonElectrostaticResult, SmdSolventDescriptors, evaluate_smd_cds, smd_cds_gradient,
    smd_intrinsic_coulomb_radius_bohr,
};

/// Supported continuum solvation formulations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum PcmKind {
    /// Conductor-like Polarizable Continuum Model (`C-PCM`).
    #[default]
    Cpcm,
    /// Integral Equation Formalism PCM (`IEF-PCM`).
    IefPcm,
    /// COSMO scaling ($f_\varepsilon = (\varepsilon - 1) / (\varepsilon + 0.5)$).
    Cosmo,
    /// Full Minnesota `SMD` (IEF-PCM with intrinsic Coulomb radii + non-electrostatic $G_{\text{CDS}}$).
    Smd,
}

/// Configuration for SwiG PCM continuum solvation (`SCRF`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PcmConfig {
    pub kind: PcmKind,
    pub solvent_name: String,
    pub dielectric_eps: f64,
    pub vdw_scale: f64,
    /// Lebedev sphere order per atom (supported: 50, 110, 194, 302, 590). Default 302.
    pub lebedev_points: usize,
}

impl Default for PcmConfig {
    fn default() -> Self {
        Self {
            kind: PcmKind::Cpcm,
            solvent_name: "Water".to_string(),
            dielectric_eps: 78.3553,
            vdw_scale: 1.2,
            lebedev_points: 302,
        }
    }
}

impl PcmConfig {
    /// Resolve built-in Gaussian/PySCF solvent dielectric constants (at 298 K).
    pub fn resolve_solvent(name: &str) -> Result<(String, f64)> {
        let key = name
            .trim()
            .to_ascii_lowercase()
            .replace(['-', '_', ' '], "");
        let (canonical, eps) = match key.as_str() {
            "water" | "h2o" => ("Water", 78.3553),
            "methanol" | "ch3oh" => ("Methanol", 32.613),
            "ethanol" | "ch3ch2oh" => ("Ethanol", 24.852),
            "acetonitrile" | "ch3cn" | "mecn" => ("Acetonitrile", 35.688),
            "dmso" | "dimethylsulfoxide" => ("DMSO", 46.826),
            "chloroform" | "chcl3" => ("Chloroform", 4.7113),
            "dichloromethane" | "ch2cl2" | "dcm" => ("Dichloromethane", 8.93),
            "thf" | "tetrahydrofuran" => ("THF", 7.4257),
            "acetone" => ("Acetone", 20.493),
            "toluene" => ("Toluene", 2.3741),
            "benzene" => ("Benzene", 2.2706),
            "cyclohexane" => ("Cyclohexane", 2.0165),
            "ccl4" | "carbontetrachloride" | "tetrachloromethane" => ("CCl4", 2.2280),
            "heptane" | "nheptane" => ("Heptane", 1.9113),
            "hexane" | "nhexane" => ("Hexane", 1.8819),
            "diethylether" | "ether" => ("DiethylEther", 4.2400),
            "dmf" | "dimethylformamide" => ("DMF", 37.219),
            "pyridine" => ("Pyridine", 12.978),
            "aceticacid" => ("AceticAcid", 6.2528),
            "fluorobenzene" => ("Fluorobenzene", 5.42),
            "chlorobenzene" => ("Chlorobenzene", 5.6968),
            "aniline" => ("Aniline", 6.8882),
            "nitromethane" => ("Nitromethane", 36.562),
            _ => {
                return Err(EngineError::UnsupportedFeature(format!(
                    "unknown PCM solvent '{name}' (specify e.g. Water, Methanol, Ethanol, Acetonitrile, DMSO, Chloroform, THF, Acetone, Toluene, Benzene)"
                )));
            }
        };
        Ok((canonical.to_string(), eps))
    }
}

/// Precomputed SwiG PCM cavity, symmetrized reaction matrix, and 3-center AO potential integrals.
#[derive(Debug, Clone)]
pub struct PcmSolver {
    pub config: PcmConfig,
    pub n_tesserae: usize,
    pub surface_area_bohr2: f64,
    pub atom_radii_bohr: Vec<f64>,
    v_nuc_grids: Vec<f64>,
    m_sym: Matrix64,
    v_ao_mats: Vec<Vec<f64>>,
    n_basis: usize,
}

impl PcmSolver {
    /// Construct SwiG tessellated cavity, factorize PCM matrix $K$, and precompute AO surface integrals.
    pub fn build(molecule: &Molecule, basis: &BasisSet, config: PcmConfig) -> Result<Self> {
        if config.dielectric_eps.is_nan()
            || config.dielectric_eps < 1.0
            || (config.dielectric_eps.is_infinite() && config.dielectric_eps.is_sign_negative())
        {
            return Err(EngineError::UnsupportedFeature(format!(
                "PCM dielectric constant eps must be >= 1.0 (or +inf), got {}",
                config.dielectric_eps
            )));
        }
        if !config.vdw_scale.is_finite() || config.vdw_scale <= 0.0 {
            return Err(EngineError::UnsupportedFeature(format!(
                "PCM vdw_scale must be finite and > 0.0, got {}",
                config.vdw_scale
            )));
        }
        let ng = config.lebedev_points;
        let xi_ng = xi_for_lebedev(ng)?;
        let unit_sphere = lebedev_sphere(ng).ok_or_else(|| {
            EngineError::UnsupportedFeature(format!("unsupported PCM Lebedev points {ng}"))
        })?;

        let n_atoms = molecule.atoms.len();
        let r_j: Vec<f64> = molecule
            .atoms
            .iter()
            .map(|a| {
                if config.kind == PcmKind::Smd {
                    Ok(smd_intrinsic_coulomb_radius_bohr(a.element.atomic_number))
                } else {
                    Ok(config.vdw_scale * modified_bondi_bohr(a.element.atomic_number)?)
                }
            })
            .collect::<Result<Vec<_>>>()?;

        let r_sw_j: Vec<f64> = r_j
            .iter()
            .map(|&r| r * (14.0 / (ng as f64)).sqrt())
            .collect();
        let r_in_j: Vec<f64> = r_j
            .iter()
            .zip(r_sw_j.iter())
            .map(|(&r, &r_sw)| {
                let ratio = r / r_sw;
                let alpha = 0.5 + ratio - (ratio * ratio - 1.0 / 28.0).sqrt();
                r - alpha * r_sw
            })
            .collect();

        let mut grid_coords: Vec<[f64; 3]> = Vec::new();
        let mut norm_vecs: Vec<[f64; 3]> = Vec::new();
        let mut weights: Vec<f64> = Vec::new();
        let mut switch_funs: Vec<f64> = Vec::new();
        let mut charge_exps: Vec<f64> = Vec::new();
        let mut r_vdw_vec: Vec<f64> = Vec::new();
        let mut areas: Vec<f64> = Vec::new();

        for ia in 0..n_atoms {
            let center = molecule.atoms[ia].position_bohr.0;
            let rad = r_j[ia];
            for &[ux, uy, uz, wang] in unit_sphere {
                let w = wang * 4.0 * PI;
                let pt = [
                    center[0] + rad * ux,
                    center[1] + rad * uy,
                    center[2] + rad * uz,
                ];
                let xi = xi_ng / (rad * w.sqrt());
                let mut swf = 1.0_f64;
                for ib in 0..n_atoms {
                    if ib == ia {
                        continue;
                    }
                    let cb = molecule.atoms[ib].position_bohr.0;
                    let d = ((pt[0] - cb[0]).powi(2)
                        + (pt[1] - cb[1]).powi(2)
                        + (pt[2] - cb[2]).powi(2))
                    .sqrt();
                    let x = (d - r_in_j[ib]) / r_sw_j[ib];
                    let f = if x < 1.0e-8 {
                        0.0
                    } else if x >= 1.0 {
                        1.0
                    } else {
                        x * x * x * (10.0 - 15.0 * x + 6.0 * x * x)
                    };
                    swf *= f;
                }
                if w * swf > 1.0e-16 {
                    grid_coords.push(pt);
                    norm_vecs.push([ux, uy, uz]);
                    weights.push(w);
                    switch_funs.push(swf);
                    charge_exps.push(xi);
                    r_vdw_vec.push(rad);
                    areas.push(w * rad * rad * swf);
                }
            }
        }

        let m = grid_coords.len();
        if m == 0 {
            return Err(EngineError::Numerical(
                "PCM generated empty cavity surface".into(),
            ));
        }
        let total_area: f64 = areas.iter().sum();

        // Build S and (if IEF-PCM or SMD) D matrices using SwiG Gaussian charges
        let need_d = matches!(config.kind, PcmKind::IefPcm | PcmKind::Smd);
        let mut s_mat = Matrix64::zeros(m, m);
        let mut d_mat = if need_d {
            Matrix64::zeros(m, m)
        } else {
            Matrix64::zeros(0, 0)
        };
        let mut f0_buf = [0.0_f64; 1];
        let two_over_sqrt_pi = 2.0 / PI.sqrt();
        let sqrt_two_over_pi = (2.0 / PI).sqrt();

        for i in 0..m {
            s_mat.set(i, i, charge_exps[i] * sqrt_two_over_pi / switch_funs[i]);
            if need_d {
                d_mat.set(
                    i,
                    i,
                    -charge_exps[i] * sqrt_two_over_pi / (2.0 * r_vdw_vec[i]),
                );
            }
            for j in (i + 1)..m {
                let dx = grid_coords[i][0] - grid_coords[j][0];
                let dy = grid_coords[i][1] - grid_coords[j][1];
                let dz = grid_coords[i][2] - grid_coords[j][2];
                let r2 = dx * dx + dy * dy + dz * dz;
                let xi_i = charge_exps[i];
                let xi_j = charge_exps[j];
                let xi_ij = (xi_i * xi_j) / (xi_i * xi_i + xi_j * xi_j).sqrt();
                let x2 = xi_ij * xi_ij * r2;
                boys_array(0, x2, &mut f0_buf);
                // erf(xi_ij * r) / r == 2 * xi_ij / sqrt(pi) * F_0(xi_ij^2 * r^2)
                let s_ij = two_over_sqrt_pi * xi_ij * f0_buf[0];
                s_mat.set(i, j, s_ij);
                s_mat.set(j, i, s_ij);

                if need_d {
                    let g_exp = (-x2).exp();
                    let factor = (s_ij - two_over_sqrt_pi * xi_ij * g_exp) / r2;
                    let d_ij = (dx * norm_vecs[j][0] + dy * norm_vecs[j][1] + dz * norm_vecs[j][2])
                        * factor;
                    let d_ji =
                        (-dx * norm_vecs[i][0] - dy * norm_vecs[i][1] - dz * norm_vecs[i][2])
                            * factor;
                    d_mat.set(i, j, d_ij);
                    d_mat.set(j, i, d_ji);
                }
            }
        }

        let eps = config.dielectric_eps;
        let (k_mat, r_mat) = match config.kind {
            PcmKind::Cpcm => {
                let f_eps = if eps.is_infinite() {
                    1.0
                } else {
                    (eps - 1.0) / eps
                };
                let mut r_m = Matrix64::zeros(m, m);
                for i in 0..m {
                    r_m.set(i, i, -f_eps);
                }
                (s_mat, r_m)
            }
            PcmKind::Cosmo => {
                let f_eps = if eps.is_infinite() {
                    1.0
                } else {
                    (eps - 1.0) / (eps + 0.5)
                };
                let mut r_m = Matrix64::zeros(m, m);
                for i in 0..m {
                    r_m.set(i, i, -f_eps);
                }
                (s_mat, r_m)
            }
            PcmKind::IefPcm | PcmKind::Smd => {
                let f_eps = if eps.is_infinite() {
                    1.0
                } else {
                    (eps - 1.0) / (eps + 1.0)
                };
                let mut da = Matrix64::zeros(m, m);
                for i in 0..m {
                    for (j, &area_j) in areas.iter().enumerate() {
                        da.set(i, j, d_mat.get(i, j) * area_j);
                    }
                }
                let das = da.matmul(&s_mat)?;
                let mut k_m = Matrix64::zeros(m, m);
                let mut r_m = Matrix64::zeros(m, m);
                let c_das = f_eps / (2.0 * PI);
                let c_da = 1.0 / (2.0 * PI);
                for i in 0..m {
                    for j in 0..m {
                        k_m.set(i, j, s_mat.get(i, j) - c_das * das.get(i, j));
                        let ident = if i == j { 1.0 } else { 0.0 };
                        r_m.set(i, j, -f_eps * (ident - c_da * da.get(i, j)));
                    }
                }
                (k_m, r_m)
            }
        };

        // Precompute symmetrized response matrix M_sym = 0.5 * (K^{-1} R + (K^{-1} R)^T)
        let x_sol = k_mat.solve_linear(&r_mat)?;
        let mut m_sym = Matrix64::zeros(m, m);
        for i in 0..m {
            for j in 0..=i {
                let avg = 0.5 * (x_sol.get(i, j) + x_sol.get(j, i));
                m_sym.set(i, j, avg);
                m_sym.set(j, i, avg);
            }
        }

        // Nuclear electrostatic potential at tesserae: sum_A Z_A * erf(xi_k * |s_k - R_A|) / |s_k - R_A|
        let mut v_nuc_grids = vec![0.0_f64; m];
        for (k, &pt) in grid_coords.iter().enumerate() {
            let xi_k = charge_exps[k];
            let mut v_n = 0.0;
            for atom in &molecule.atoms {
                let ra = atom.position_bohr.0;
                let r2 =
                    (pt[0] - ra[0]).powi(2) + (pt[1] - ra[1]).powi(2) + (pt[2] - ra[2]).powi(2);
                boys_array(0, xi_k * xi_k * r2, &mut f0_buf);
                v_n += atom.nuclear_charge * two_over_sqrt_pi * xi_k * f0_buf[0];
            }
            v_nuc_grids[k] = v_n;
        }

        // Electronic 3-center Coulomb potential matrices <mu | erf(xi_k |r - s_k|) / |r - s_k| | nu>
        let charges_param: Vec<([f64; 3], f64)> = grid_coords
            .iter()
            .zip(charge_exps.iter())
            .map(|(&pt, &xi)| (pt, xi * xi))
            .collect();
        let ao_mats = compute_gaussian_charge_potentials(basis, &charges_param)?;
        let n_basis = basis.n_basis();
        let v_ao_mats: Vec<Vec<f64>> = ao_mats
            .into_iter()
            .map(|mat| {
                let mut flat = Vec::with_capacity(n_basis * n_basis);
                for r in 0..n_basis {
                    for c in 0..n_basis {
                        flat.push(mat.get(r, c));
                    }
                }
                flat
            })
            .collect();

        Ok(Self {
            config,
            n_tesserae: m,
            surface_area_bohr2: total_area,
            atom_radii_bohr: r_j,
            v_nuc_grids,
            m_sym,
            v_ao_mats,
            n_basis,
        })
    }

    /// Compute apparent surface charges $q_{\text{sym}}$, solvation energy $E_{\text{PCM}}$,
    /// and AO solvation Fock contribution $V_{\text{PCM}}$ for a total density matrix $P_{\text{tot}}$.
    pub fn compute_energy_and_potential(
        &self,
        total_density_row_major: &[f64],
    ) -> Result<(f64, Vec<f64>)> {
        let (e_pcm, v_pcm, _q_sym) =
            self.compute_energy_potential_and_charges(total_density_row_major)?;
        Ok((e_pcm, v_pcm))
    }

    /// Compute solvation energy $E_{\text{PCM}}$, AO Fock contribution $V_{\text{PCM}}$,
    /// and apparent surface charges $q_{\text{sym}}$ for a total density matrix $P_{\text{tot}}$.
    pub fn compute_energy_potential_and_charges(
        &self,
        total_density_row_major: &[f64],
    ) -> Result<(f64, Vec<f64>, Vec<f64>)> {
        let n2 = self.n_basis * self.n_basis;
        if total_density_row_major.len() != n2 {
            return Err(EngineError::LinearAlgebra(format!(
                "PCM expected {} density elements, got {}",
                n2,
                total_density_row_major.len()
            )));
        }
        let m = self.n_tesserae;
        let mut v_tot = vec![0.0_f64; m];
        for k in 0..m {
            let b_k = &self.v_ao_mats[k];
            let mut v_e = 0.0;
            for idx in 0..n2 {
                v_e += total_density_row_major[idx] * b_k[idx];
            }
            v_tot[k] = self.v_nuc_grids[k] - v_e;
        }

        let mut q_sym = vec![0.0_f64; m];
        let mut e_pcm = 0.0;
        for (i, q_i) in q_sym.iter_mut().enumerate() {
            let mut acc = 0.0;
            for (j, &vj) in v_tot.iter().enumerate() {
                acc += self.m_sym.get(i, j) * vj;
            }
            *q_i = acc;
            e_pcm += 0.5 * acc * v_tot[i];
        }

        let mut v_pcm = vec![0.0_f64; n2];
        for (k, &qk) in q_sym.iter().enumerate() {
            let b_k = &self.v_ao_mats[k];
            for idx in 0..n2 {
                v_pcm[idx] -= qk * b_k[idx];
            }
        }
        Ok((e_pcm, v_pcm, q_sym))
    }
}

impl ExternalPotential for PcmSolver {
    fn evaluate(&self, total_density_row_major: &[f64], n_basis: usize) -> Result<(f64, Vec<f64>)> {
        if n_basis != self.n_basis {
            return Err(EngineError::LinearAlgebra(format!(
                "PCM basis mismatch: expected {}, got {n_basis}",
                self.n_basis
            )));
        }
        self.compute_energy_and_potential(total_density_row_major)
    }
}

/// Modified Bondi van der Waals radius in Bohr across the periodic table.
pub fn modified_bondi_bohr(z: u8) -> Result<f64> {
    let r_ang = match z {
        1 => 1.10,       // modified Bondi H radius
        2 => 1.40,       // He
        3 => 1.82,       // Li
        4 => 1.53,       // Be
        5 => 1.92,       // B
        6 => 1.70,       // C
        7 => 1.55,       // N
        8 => 1.52,       // O
        9 => 1.47,       // F
        10 => 1.54,      // Ne
        11 => 2.27,      // Na
        12 => 1.73,      // Mg
        13 => 1.84,      // Al
        14 => 2.10,      // Si
        15 => 1.80,      // P
        16 => 1.80,      // S
        17 => 1.75,      // Cl
        18 => 1.88,      // Ar
        19 => 2.75,      // K
        20 => 2.31,      // Ca
        21..=30 => 1.65, // 3d TMs (Bondi/Mantina average)
        31 => 1.87,      // Ga
        32 => 2.11,      // Ge
        33 => 1.85,      // As
        34 => 1.90,      // Se
        35 => 1.85,      // Br
        36 => 2.02,      // Kr
        37 => 3.03,      // Rb
        38 => 2.49,      // Sr
        39..=48 => 1.80, // 4d TMs
        49 => 1.93,      // In
        50 => 2.17,      // Sn
        51 => 2.06,      // Sb
        52 => 2.06,      // Te
        53 => 1.98,      // I
        54 => 2.16,      // Xe
        55 => 3.43,      // Cs
        56 => 2.68,      // Ba
        57..=80 => 1.95, // lanthanides & 5d TMs
        81 => 1.96,      // Tl
        82 => 2.02,      // Pb
        83 => 2.07,      // Bi
        84..=94 => 2.05, // Po..Pu
        _ => {
            return Err(EngineError::UnsupportedFeature(format!(
                "PCM modified Bondi radius not tabulated for Z={z}"
            )));
        }
    };
    Ok(r_ang * ANGSTROM_TO_BOHR)
}

fn xi_for_lebedev(ng: usize) -> Result<f64> {
    // Lange & Herbert / J. Chem. Phys. 122, 194110 (2005) Table II
    match ng {
        50 => Ok(4.892_506_732_95),
        110 => Ok(4.901_010_609_87),
        194 => Ok(4.903_376_442_48),
        302 => Ok(4.904_980_881_69),
        590 => Ok(4.906_240_713_59),
        _ => Err(EngineError::UnsupportedFeature(format!(
            "unsupported Lebedev order {ng} for SwiG PCM (supported: 50, 110, 194, 302, 590)"
        ))),
    }
}
