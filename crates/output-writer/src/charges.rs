//! Electrostatic-potential (ESP) fitted atomic charges: `CHELPG` (cubic vdW grid)
//! and `MK` / Merz-Kollman (multi-shell Connolly surfaces) with Lagrange charge constraint.

use basis_sets::BasisSet;
use linear_algebra::Matrix64;
use molecular_integrals::evaluate_esp_at_points;
use molecule_model::Molecule;
use quantum_types::{ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, EngineError, Result};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum EspGridKind {
    /// Breneman-Wiberg CHELPG cubic grid (up to 2.8 Å outside vdW shells).
    ChelpG,
    /// Merz-Kollman / Singh 4-shell spherical surface grid (`1.4x, 1.6x, 1.8x, 2.0x` vdW).
    MerzKollman,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EspChargeResult {
    pub kind: EspGridKind,
    pub n_grid_points: usize,
    pub atomic_charges: Vec<f64>,
    pub rms_esp_error_ha: f64,
    pub rrms: f64,
    pub fitted_dipole_debye: f64,
    pub qm_dipole_debye: f64,
}

/// Bondi van der Waals radius in Å for ESP grid exclusion.
fn esp_vdw_radius_ang(z: u8) -> f64 {
    match z {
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
        _ => 2.00,
    }
}

/// Fit `CHELPG` or `MK` atomic partial charges to the QM molecular electrostatic potential
/// under exact total-charge conservation $\sum_A q_A = Q_{\text{tot}}$.
pub fn compute_esp_charges(
    molecule: &Molecule,
    basis: &BasisSet,
    density_row_major: &[f64],
    kind: EspGridKind,
) -> Result<EspChargeResult> {
    let n_atoms = molecule.atoms.len();
    if n_atoms == 0 {
        return Err(EngineError::InvalidGeometry(
            "Empty molecule for ESP fit".into(),
        ));
    }

    let r_vdw_bohr: Vec<f64> = molecule
        .atoms
        .iter()
        .map(|a| esp_vdw_radius_ang(a.element.atomic_number) * ANGSTROM_TO_BOHR)
        .collect();

    let points = match kind {
        EspGridKind::ChelpG => generate_chelpg_grid(molecule, &r_vdw_bohr),
        EspGridKind::MerzKollman => generate_mk_grid(molecule, &r_vdw_bohr),
    };
    if points.is_empty() {
        return Err(EngineError::Numerical(
            "ESP grid generation produced zero valid exterior points".into(),
        ));
    }

    let v_qm = evaluate_esp_at_points(molecule, basis, density_row_major, &points)?;
    let n_pts = points.len();

    // Design matrix inverse distances A[k, A] = 1 / |r_k - R_A|
    let mut inv_r = vec![0.0_f64; n_pts * n_atoms];
    for (k, &pt) in points.iter().enumerate() {
        for (a, atom) in molecule.atoms.iter().enumerate() {
            let ra = atom.position_bohr.0;
            let d = ((pt[0] - ra[0]).powi(2) + (pt[1] - ra[1]).powi(2) + (pt[2] - ra[2]).powi(2))
                .sqrt()
                .max(1.0e-6);
            inv_r[k * n_atoms + a] = 1.0 / d;
        }
    }

    // Augmented Lagrange normal equations: [2 A^T A, 1; 1^T, 0] [q; lam] = [2 A^T V; Q_tot]
    let dim = n_atoms + 1;
    let mut lhs = Matrix64::zeros(dim, dim);
    let mut rhs = Matrix64::zeros(dim, 1);

    for a in 0..n_atoms {
        lhs.set(a, n_atoms, 1.0);
        lhs.set(n_atoms, a, 1.0);
        let mut atv = 0.0;
        for k in 0..n_pts {
            atv += inv_r[k * n_atoms + a] * v_qm[k];
        }
        rhs.set(a, 0, atv);

        for b in 0..=a {
            let mut ata = 0.0;
            for k in 0..n_pts {
                ata += inv_r[k * n_atoms + a] * inv_r[k * n_atoms + b];
            }
            lhs.set(a, b, ata);
            lhs.set(b, a, ata);
        }
        // Mild Tikhonov regularization on normal matrix only (prevents collinear buried-atom SVD blowup)
        lhs.set(a, a, lhs.get(a, a) + 1.0e-8);
    }
    rhs.set(n_atoms, 0, f64::from(molecule.charge.0));

    let sol = lhs.solve_linear(&rhs)?;
    let atomic_charges: Vec<f64> = (0..n_atoms).map(|a| sol.get(a, 0)).collect();

    // Residual statistics
    let mut sq_err = 0.0;
    let mut sq_ref = 0.0;
    for k in 0..n_pts {
        let mut v_fit = 0.0;
        for a in 0..n_atoms {
            v_fit += atomic_charges[a] * inv_r[k * n_atoms + a];
        }
        let d = v_fit - v_qm[k];
        sq_err += d * d;
        sq_ref += v_qm[k] * v_qm[k];
    }
    let rms_esp_error_ha = (sq_err / (n_pts as f64)).sqrt();
    let rrms = if sq_ref > 1.0e-18 {
        (sq_err / sq_ref).sqrt()
    } else {
        0.0
    };

    // Compare dipole from fitted charges vs exact QM dipole
    let mut dip_fit = [0.0_f64; 3];
    for (a, atom) in molecule.atoms.iter().enumerate() {
        for q in 0..3 {
            dip_fit[q] += atomic_charges[a] * atom.position_bohr.0[q];
        }
    }
    let fitted_dipole_debye = (dip_fit[0].powi(2) + dip_fit[1].powi(2) + dip_fit[2].powi(2)).sqrt()
        * quantum_types::constants::AU_TO_DEBYE;

    // QM dipole from nuclear charges & Mulliken-like trace(D * mu) -> evaluate exact dipole via 1e ints
    let one_e = molecular_integrals::compute_one_electron_integrals(molecule, basis)?;
    let nb = basis.n_basis();
    let mut dip_qm = [0.0; 3];
    for atom in &molecule.atoms {
        for q in 0..3 {
            dip_qm[q] += atom.nuclear_charge * atom.position_bohr.0[q];
        }
    }
    let d_mats = [&one_e.dipole_x, &one_e.dipole_y, &one_e.dipole_z];
    for mu in 0..nb {
        for nu in 0..nb {
            let p_mn = density_row_major[mu * nb + nu];
            for q in 0..3 {
                dip_qm[q] -= p_mn * d_mats[q].get(mu, nu);
            }
        }
    }
    let qm_dipole_debye = (dip_qm[0].powi(2) + dip_qm[1].powi(2) + dip_qm[2].powi(2)).sqrt()
        * quantum_types::constants::AU_TO_DEBYE;

    Ok(EspChargeResult {
        kind,
        n_grid_points: n_pts,
        atomic_charges,
        rms_esp_error_ha,
        rrms,
        fitted_dipole_debye,
        qm_dipole_debye,
    })
}

fn generate_chelpg_grid(molecule: &Molecule, r_vdw_bohr: &[f64]) -> Vec<[f64; 3]> {
    let r_max = 2.8 * ANGSTROM_TO_BOHR;
    let mut min_c = [f64::INFINITY; 3];
    let mut max_c = [f64::NEG_INFINITY; 3];
    for (a, atom) in molecule.atoms.iter().enumerate() {
        let pad = r_vdw_bohr[a].max(r_max);
        for q in 0..3 {
            min_c[q] = min_c[q].min(atom.position_bohr.0[q] - pad);
            max_c[q] = max_c[q].max(atom.position_bohr.0[q] + pad);
        }
    }
    // Target ~0.45-0.65 Å spacing capping total grid candidate count
    let dx_ang = 0.55_f64;
    let step = dx_ang * ANGSTROM_TO_BOHR;
    let nx = (((max_c[0] - min_c[0]) / step).ceil() as usize).clamp(4, 30);
    let ny = (((max_c[1] - min_c[1]) / step).ceil() as usize).clamp(4, 30);
    let nz = (((max_c[2] - min_c[2]) / step).ceil() as usize).clamp(4, 30);
    let sx = (max_c[0] - min_c[0]) / (nx as f64);
    let sy = (max_c[1] - min_c[1]) / (ny as f64);
    let sz = (max_c[2] - min_c[2]) / (nz as f64);
    let _ = BOHR_TO_ANGSTROM;

    let mut pts = Vec::new();
    for ix in 0..=nx {
        let x = min_c[0] + (ix as f64) * sx;
        for iy in 0..=ny {
            let y = min_c[1] + (iy as f64) * sy;
            for iz in 0..=nz {
                let z = min_c[2] + (iz as f64) * sz;
                let mut inside_vdw = false;
                let mut within_outer = false;
                for (a, atom) in molecule.atoms.iter().enumerate() {
                    let ra = atom.position_bohr.0;
                    let d =
                        ((x - ra[0]).powi(2) + (y - ra[1]).powi(2) + (z - ra[2]).powi(2)).sqrt();
                    if d < r_vdw_bohr[a] {
                        inside_vdw = true;
                        break;
                    }
                    if d <= r_vdw_bohr[a] + r_max {
                        within_outer = true;
                    }
                }
                if !inside_vdw && within_outer {
                    pts.push([x, y, z]);
                }
            }
        }
    }
    pts
}

fn generate_mk_grid(molecule: &Molecule, r_vdw_bohr: &[f64]) -> Vec<[f64; 3]> {
    let shells = [1.4_f64, 1.6, 1.8, 2.0];
    let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    // Use octahedral symmetrized directions from octant-1 Fibonacci seeds so C2v/D2h symmetry is preserved
    let n_seed = 8usize;
    let mut dirs = Vec::with_capacity(n_seed * 8);
    for k in 0..n_seed {
        let u = ((k as f64) + 0.5) / (n_seed as f64);
        let z = u;
        let r_xy = (1.0 - z * z).max(0.0).sqrt();
        let phi = (golden * (k as f64)).rem_euclid(0.5 * std::f64::consts::PI);
        let x = r_xy * phi.cos();
        let y = r_xy * phi.sin();
        for sx in [-1.0, 1.0] {
            for sy in [-1.0, 1.0] {
                for sz in [-1.0, 1.0] {
                    dirs.push([sx * x, sy * y, sz * z]);
                }
            }
        }
    }
    let mut pts = Vec::new();

    for &scale in &shells {
        for (a, atom) in molecule.atoms.iter().enumerate() {
            let rad = scale * r_vdw_bohr[a];
            let ca = atom.position_bohr.0;
            for &d in &dirs {
                let pt = [ca[0] + rad * d[0], ca[1] + rad * d[1], ca[2] + rad * d[2]];
                let mut valid = true;
                for (b, other) in molecule.atoms.iter().enumerate() {
                    if b == a {
                        continue;
                    }
                    let cb = other.position_bohr.0;
                    let dist = ((pt[0] - cb[0]).powi(2)
                        + (pt[1] - cb[1]).powi(2)
                        + (pt[2] - cb[2]).powi(2))
                    .sqrt();
                    if dist < scale * r_vdw_bohr[b] - 1.0e-5 {
                        valid = false;
                        break;
                    }
                }
                if valid {
                    pts.push(pt);
                }
            }
        }
    }
    pts
}
