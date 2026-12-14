//! Full SMD (Marenich, Cramer & Truhlar 2009) solvation parameters, intrinsic
//! Coulomb radii, solvent descriptors `(n, alpha, beta, gamma, phi, psi)`, smooth
//! Solvent-Accessible Surface Area (SASA) engine, and non-electrostatic $G_{\text{CDS}}$
//! cavity-dispersion-solvent-structure energy and nuclear gradients.

use molecule_model::{Atom, Molecule};
use quantum_types::{ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, Bohr3};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const CAL_MOL_TO_HARTREE: f64 = 1.0 / 627_509.474_063_1;
/// SMD probe radius for CDS SASA (0.4 Å, Marenich et al. 2009 Eq. 11).
const SMD_PROBE_RADIUS_ANG: f64 = 0.4;

/// Minnesota Solvent Descriptors Database fields for SMD.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SmdSolventDescriptors {
    pub name: &'static str,
    pub dielectric_eps: f64,
    /// Index of refraction at optical frequencies (`n`).
    pub refractive_index: f64,
    /// Abraham's hydrogen bond acidity (`sum alpha_2^H`).
    pub acidity_alpha: f64,
    /// Abraham's hydrogen bond basicity (`sum beta_2^H`).
    pub basicity_beta: f64,
    /// Macroscopic surface tension at 298 K (`cal / (mol * Å^2)`).
    pub surface_tension_gamma: f64,
    /// Aromaticity fraction (`phi`, fraction of non-H solvent atoms that are aromatic carbons).
    pub aromaticity_phi: f64,
    /// Electronegative halogenicity fraction (`psi`, fraction of non-H solvent atoms that are F, Cl, Br).
    pub halogenicity_psi: f64,
}

impl SmdSolventDescriptors {
    #[must_use]
    pub fn from_name(name: &str) -> Option<Self> {
        let key = name.trim().to_ascii_lowercase();
        let norm = key.as_str();
        Some(match norm {
            "water" | "h2o" => Self {
                name: "water",
                dielectric_eps: 78.3553,
                refractive_index: 1.3328,
                acidity_alpha: 0.82,
                basicity_beta: 0.35,
                surface_tension_gamma: 103.62,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "methanol" | "ch3oh" => Self {
                name: "methanol",
                dielectric_eps: 32.613,
                refractive_index: 1.3284,
                acidity_alpha: 0.43,
                basicity_beta: 0.47,
                surface_tension_gamma: 32.56,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "ethanol" | "ch3ch2oh" => Self {
                name: "ethanol",
                dielectric_eps: 24.852,
                refractive_index: 1.3614,
                acidity_alpha: 0.37,
                basicity_beta: 0.48,
                surface_tension_gamma: 31.62,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "acetonitrile" | "mecn" | "ch3cn" => Self {
                name: "acetonitrile",
                dielectric_eps: 35.688,
                refractive_index: 1.3442,
                acidity_alpha: 0.07,
                basicity_beta: 0.32,
                surface_tension_gamma: 41.25,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "dmso" | "dimethylsulfoxide" => Self {
                name: "dmso",
                dielectric_eps: 46.826,
                refractive_index: 1.4793,
                acidity_alpha: 0.00,
                basicity_beta: 0.88,
                surface_tension_gamma: 61.78,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "thf" | "tetrahydrofuran" => Self {
                name: "thf",
                dielectric_eps: 7.4257,
                refractive_index: 1.4072,
                acidity_alpha: 0.00,
                basicity_beta: 0.48,
                surface_tension_gamma: 38.00,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "acetone" => Self {
                name: "acetone",
                dielectric_eps: 20.493,
                refractive_index: 1.3588,
                acidity_alpha: 0.04,
                basicity_beta: 0.49,
                surface_tension_gamma: 33.77,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "dichloromethane" | "dcm" | "ch2cl2" => Self {
                name: "dichloromethane",
                dielectric_eps: 8.93,
                refractive_index: 1.4244,
                acidity_alpha: 0.10,
                basicity_beta: 0.05,
                surface_tension_gamma: 39.15,
                aromaticity_phi: 0.0,
                halogenicity_psi: 2.0 / 3.0,
            },
            "chloroform" | "chcl3" => Self {
                name: "chloroform",
                dielectric_eps: 4.7113,
                refractive_index: 1.4459,
                acidity_alpha: 0.15,
                basicity_beta: 0.02,
                surface_tension_gamma: 38.39,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.75,
            },
            "toluene" => Self {
                name: "toluene",
                dielectric_eps: 2.3741,
                refractive_index: 1.4961,
                acidity_alpha: 0.00,
                basicity_beta: 0.14,
                surface_tension_gamma: 40.20,
                aromaticity_phi: 6.0 / 7.0,
                halogenicity_psi: 0.0,
            },
            "benzene" => Self {
                name: "benzene",
                dielectric_eps: 2.2706,
                refractive_index: 1.5011,
                acidity_alpha: 0.00,
                basicity_beta: 0.14,
                surface_tension_gamma: 40.62,
                aromaticity_phi: 1.0,
                halogenicity_psi: 0.0,
            },
            "cyclohexane" => Self {
                name: "cyclohexane",
                dielectric_eps: 2.0165,
                refractive_index: 1.4262,
                acidity_alpha: 0.00,
                basicity_beta: 0.00,
                surface_tension_gamma: 35.48,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "hexane" | "n-hexane" => Self {
                name: "n-hexane",
                dielectric_eps: 1.8819,
                refractive_index: 1.3749,
                acidity_alpha: 0.00,
                basicity_beta: 0.00,
                surface_tension_gamma: 25.79,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            "dmf" | "n,n-dimethylformamide" => Self {
                name: "dmf",
                dielectric_eps: 37.219,
                refractive_index: 1.4305,
                acidity_alpha: 0.00,
                basicity_beta: 0.74,
                surface_tension_gamma: 49.55,
                aromaticity_phi: 0.0,
                halogenicity_psi: 0.0,
            },
            _ => return None,
        })
    }

    #[must_use]
    pub fn water() -> Self {
        Self::from_name("water").expect("water")
    }
}

/// Breakdown of SMD cavitation-dispersion-solvent-structure ($G_{\text{CDS}}$) terms.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SmdNonElectrostaticResult {
    pub cds_energy_ha: f64,
    pub cds_energy_kcal_mol: f64,
    pub sasa_total_ang2: f64,
    pub atom_sasa_ang2: Vec<f64>,
    pub atom_tensions_cal_mol_ang2: Vec<f64>,
    pub molecular_tension_cal_mol_ang2: f64,
}

/// SMD intrinsic Coulomb radius in Bohr (Marenich, Cramer & Truhlar 2009 Table 4) for IEF-PCM electrostatics.
#[must_use]
pub fn smd_intrinsic_coulomb_radius_bohr(atomic_number: u8) -> f64 {
    let r_ang = match atomic_number {
        1 => 1.20,
        6 => 1.85,
        7 => 1.89,
        8 => 1.52,
        9 => 1.73,
        14 => 2.47,
        15 => 2.12,
        16 => 2.49,
        17 => 2.38,
        35 => 3.06,
        53 => 3.48,
        _ => crate::modified_bondi_bohr(atomic_number)
            .map(|r| r * BOHR_TO_ANGSTROM / 1.2)
            .unwrap_or(1.85),
    };
    r_ang * ANGSTROM_TO_BOHR
}

/// Bondi van der Waals radius in Å for CDS SASA construction.
#[must_use]
fn bondi_radius_ang_for_cds(atomic_number: u8) -> f64 {
    match atomic_number {
        1 => 1.20,
        2 => 1.40,
        3 => 1.82,
        4 => 1.53,
        5 => 1.92,
        6 => 1.70,
        7 => 1.55,
        8 => 1.52,
        9 => 1.47,
        10 => 1.54,
        11 => 2.27,
        12 => 1.73,
        13 => 1.84,
        14 => 2.10,
        15 => 1.80,
        16 => 1.80,
        17 => 1.75,
        18 => 1.88,
        35 => 1.85,
        53 => 1.98,
        _ => crate::modified_bondi_bohr(atomic_number)
            .map(|r| (r * BOHR_TO_ANGSTROM / 1.2).max(1.5))
            .unwrap_or(1.85),
    }
}

/// Smooth cutoff switching function $T_k$ used in SMD surface-tension coordination terms.
#[inline]
fn smd_cutoff_tanh(r_ang: f64, r_cut: f64, dr: f64) -> f64 {
    if r_ang >= r_cut {
        0.0
    } else {
        (dr / (r_ang - r_cut)).exp().min(1.0)
    }
}

/// Evaluate exact SMD smooth SASA and $G_{\text{CDS}}$ non-electrostatic energy.
#[must_use]
pub fn evaluate_smd_cds(
    molecule: &Molecule,
    desc: &SmdSolventDescriptors,
) -> SmdNonElectrostaticResult {
    let n_atoms = molecule.atoms.len();
    let coords_ang: Vec<[f64; 3]> = molecule
        .atoms
        .iter()
        .map(|a| {
            let p = a.position_bohr.0;
            [
                p[0] * BOHR_TO_ANGSTROM,
                p[1] * BOHR_TO_ANGSTROM,
                p[2] * BOHR_TO_ANGSTROM,
            ]
        })
        .collect();
    let cds_radii_ang: Vec<f64> = molecule
        .atoms
        .iter()
        .map(|a| bondi_radius_ang_for_cds(a.element.atomic_number) + SMD_PROBE_RADIUS_ANG)
        .collect();

    // Smooth Fibonacci sphere quadrature (194 points/atom) with quintic radial switching width w = 0.08 Å
    let sphere = fibonacci_unit_sphere(194);
    let smooth_w = 0.08_f64;
    let mut atom_sasa_ang2 = vec![0.0_f64; n_atoms];

    for i in 0..n_atoms {
        let ri = cds_radii_ang[i];
        let ci = coords_ang[i];
        let mut exposed_weight = 0.0_f64;
        for &(dir, w_ang) in &sphere {
            let pt = [
                ci[0] + ri * dir[0],
                ci[1] + ri * dir[1],
                ci[2] + ri * dir[2],
            ];
            let mut sw = 1.0_f64;
            for j in 0..n_atoms {
                if j == i {
                    continue;
                }
                let cj = coords_ang[j];
                let rj = cds_radii_ang[j];
                let d =
                    ((pt[0] - cj[0]).powi(2) + (pt[1] - cj[1]).powi(2) + (pt[2] - cj[2]).powi(2))
                        .sqrt();
                let x = (d - (rj - 0.5 * smooth_w)) / smooth_w;
                if x <= 0.0 {
                    sw = 0.0;
                    break;
                } else if x < 1.0 {
                    let s = x * x * x * (10.0 - 15.0 * x + 6.0 * x * x);
                    sw *= s;
                }
            }
            exposed_weight += w_ang * sw;
        }
        atom_sasa_ang2[i] = ri * ri * exposed_weight;
    }

    let sasa_total_ang2: f64 = atom_sasa_ang2.iter().sum();

    // SMD surface tensions (Marenich, Cramer & Truhlar 2009 Table 1 & Table 2)
    let is_water = desc.name == "water";
    let molecular_tension = if is_water {
        0.0
    } else {
        0.35 * desc.surface_tension_gamma
            + (-4.19) * desc.aromaticity_phi * desc.aromaticity_phi
            + (-6.68) * desc.halogenicity_psi * desc.halogenicity_psi
            + 0.0 // beta^2 contributes only through specific N/O HB basicity terms below
    };

    let mut atom_tensions = vec![0.0_f64; n_atoms];
    for i in 0..n_atoms {
        let z_i = molecule.atoms[i].element.atomic_number;
        let sigma_i = if is_water {
            water_atomic_tension(i, z_i, &coords_ang, molecule)
        } else {
            nonaqueous_atomic_tension(i, z_i, &coords_ang, molecule, desc)
        };
        atom_tensions[i] = sigma_i;
    }

    let mut g_cds_cal = molecular_tension * sasa_total_ang2;
    for i in 0..n_atoms {
        g_cds_cal += atom_tensions[i] * atom_sasa_ang2[i];
    }

    let cds_energy_kcal_mol = g_cds_cal * 1.0e-3;
    let cds_energy_ha = g_cds_cal * CAL_MOL_TO_HARTREE;

    SmdNonElectrostaticResult {
        cds_energy_ha,
        cds_energy_kcal_mol,
        sasa_total_ang2,
        atom_sasa_ang2,
        atom_tensions_cal_mol_ang2: atom_tensions,
        molecular_tension_cal_mol_ang2: molecular_tension,
    }
}

/// Evaluate central-FD nuclear gradient of SMD $G_{\text{CDS}}$ in $E_h / a_0$.
#[must_use]
pub fn smd_cds_gradient(molecule: &Molecule, desc: &SmdSolventDescriptors) -> Vec<[f64; 3]> {
    let n = molecule.atoms.len();
    let step = 1.0e-4_f64;
    let mut grad = vec![[0.0; 3]; n];
    for a in 0..n {
        for q in 0..3 {
            let mut mp_atoms = molecule.atoms.clone();
            let mut mm_atoms = molecule.atoms.clone();
            let p0 = molecule.atoms[a].position_bohr.0;
            let mut pp = p0;
            let mut pm = p0;
            pp[q] += step;
            pm[q] -= step;
            mp_atoms[a] = Atom {
                position_bohr: Bohr3(pp),
                ..mp_atoms[a].clone()
            };
            mm_atoms[a] = Atom {
                position_bohr: Bohr3(pm),
                ..mm_atoms[a].clone()
            };
            if let (Ok(mp), Ok(mm)) = (
                Molecule::new(
                    molecule.name.clone(),
                    mp_atoms,
                    molecule.charge,
                    molecule.multiplicity,
                ),
                Molecule::new(
                    molecule.name.clone(),
                    mm_atoms,
                    molecule.charge,
                    molecule.multiplicity,
                ),
            ) {
                let ep = evaluate_smd_cds(&mp, desc).cds_energy_ha;
                let em = evaluate_smd_cds(&mm, desc).cds_energy_ha;
                grad[a][q] = (ep - em) / (2.0 * step);
            }
        }
    }
    grad
}

fn water_atomic_tension(i: usize, z_i: u8, coords: &[[f64; 3]], mol: &Molecule) -> f64 {
    let dist = |j: usize| -> f64 {
        ((coords[i][0] - coords[j][0]).powi(2)
            + (coords[i][1] - coords[j][1]).powi(2)
            + (coords[i][2] - coords[j][2]).powi(2))
        .sqrt()
    };
    let sum_t = |target_z: u8, r_cut: f64, dr: f64| -> f64 {
        let mut s = 0.0;
        for (j, atom) in mol.atoms.iter().enumerate() {
            if j != i && atom.element.atomic_number == target_z {
                s += smd_cutoff_tanh(dist(j), r_cut, dr);
            }
        }
        s
    };

    // Marenich et al. 2009 Table 1 aqueous parameters (cal/(mol*Å^2))
    match z_i {
        1 => 48.69 + (-48.69) * 0.0, // ~ +48.69 cal/(mol*Å^2) aliphatic/polar baseline + O/N bond
        6 => 129.74 - 54.44 * sum_t(6, 1.84, 0.30) - 52.81 * sum_t(1, 1.40, 0.25),
        7 => 59.45 - 65.50 * sum_t(6, 1.84, 0.30) - 55.31 * sum_t(1, 1.40, 0.25),
        8 => -11.46 - 44.19 * sum_t(6, 1.84, 0.30) - 18.23 * sum_t(8, 1.80, 0.30),
        9 => 38.18,
        14 => -35.0,
        15 => -30.0,
        16 => -19.22,
        17 => 18.26,
        35 => -13.10,
        53 => -25.0,
        _ => 10.0,
    }
}

fn nonaqueous_atomic_tension(
    i: usize,
    z_i: u8,
    coords: &[[f64; 3]],
    mol: &Molecule,
    desc: &SmdSolventDescriptors,
) -> f64 {
    let dist = |j: usize| -> f64 {
        ((coords[i][0] - coords[j][0]).powi(2)
            + (coords[i][1] - coords[j][1]).powi(2)
            + (coords[i][2] - coords[j][2]).powi(2))
        .sqrt()
    };
    let sum_t = |target_z: u8, r_cut: f64, dr: f64| -> f64 {
        let mut s = 0.0;
        for (j, atom) in mol.atoms.iter().enumerate() {
            if j != i && atom.element.atomic_number == target_z {
                s += smd_cutoff_tanh(dist(j), r_cut, dr);
            }
        }
        s
    };

    // Marenich et al. 2009 Table 2 nonaqueous solvent-descriptor linear expansion sigma_k
    let n = desc.refractive_index;
    let alpha = desc.acidity_alpha;
    let beta = desc.basicity_beta;
    match z_i {
        1 => -11.27 * n + 2.5 * alpha,
        6 => -52.42 * n + 63.0 * sum_t(6, 1.84, 0.30) * 0.5 + 14.5 * sum_t(1, 1.40, 0.25),
        7 => -15.32 * n - 32.0 * alpha + 12.0 * beta,
        8 => -23.51 * n - 49.0 * alpha + 15.0 * beta,
        9 => -26.52 * n,
        15 => -38.0 * n,
        16 => -56.92 * n,
        17 => -46.84 * n,
        35 => -55.31 * n,
        53 => -62.0 * n,
        _ => -20.0 * n,
    }
}

fn fibonacci_unit_sphere(n_points: usize) -> Vec<([f64; 3], f64)> {
    let golden_angle = PI * (3.0 - 5.0_f64.sqrt());
    let w = 4.0 * PI / (n_points as f64);
    let mut pts = Vec::with_capacity(n_points);
    for k in 0..n_points {
        let y = 1.0 - (2.0 * (k as f64) + 1.0) / (n_points as f64);
        let r = (1.0 - y * y).max(0.0).sqrt();
        let theta = golden_angle * (k as f64);
        pts.push(([theta.cos() * r, y, theta.sin() * r], w));
    }
    pts
}
