//! Equilibrium molecular geometry optimizer (`Opt`) using projected Cartesian
//! trust-radius BFGS / Rational Function Optimization and ML Kriging surrogate optimization.

pub mod internals;
pub mod ml_optimizer;
pub mod scan_irc_ts;

use gradients::NuclearGradient;
use linear_algebra::Matrix64;
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, EngineError, Result};
use serde::{Deserialize, Serialize};

pub use internals::{
    InternalPrimitive, ModRedundantAction, ModRedundantSpec, build_redundant_internals,
    evaluate_internals_and_b, internal_diff, step_internals_to_cartesian,
    wilson_generalized_inverse,
};
pub use ml_optimizer::{GradientEnhancedKriging, MlPotentialProvider, OptAlgorithm};
pub use scan_irc_ts::{
    IrcDirection, IrcPoint, IrcResult, ScanMode, ScanPoint, ScanResult, TsOptResult,
    optimize_mod_redundant, optimize_ts, qst_initial_guess, run_coordinate_scan, run_irc,
};

/// Convergence tolerance presets matching Gaussian 16 `Opt`, `Opt=Tight`, and `Opt=Loose`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum OptThresholdPreset {
    Loose,
    #[default]
    Normal,
    Tight,
}

impl OptThresholdPreset {
    /// Returns `(max_force, rms_force, max_disp, rms_disp)` in atomic units ($E_h/a_0$ and $a_0$).
    #[must_use]
    pub const fn thresholds(self) -> (f64, f64, f64, f64) {
        match self {
            Self::Loose => (2.5e-3, 1.7e-3, 1.0e-2, 6.7e-3),
            Self::Normal => (4.5e-4, 3.0e-4, 1.8e-3, 1.2e-3),
            Self::Tight => (1.5e-5, 1.0e-5, 6.0e-5, 4.0e-5),
        }
    }
}

/// Configuration for geometry optimization.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OptConfig {
    pub max_steps: usize,
    pub max_force_tol: f64,
    pub rms_force_tol: f64,
    pub max_disp_tol: f64,
    pub rms_disp_tol: f64,
    pub initial_trust_radius_bohr: f64,
    pub max_trust_radius_bohr: f64,
    #[serde(default)]
    pub algorithm: OptAlgorithm,
}

impl OptConfig {
    #[must_use]
    pub fn from_preset(preset: OptThresholdPreset) -> Self {
        let (max_f, rms_f, max_d, rms_d) = preset.thresholds();
        Self {
            max_steps: 64,
            max_force_tol: max_f,
            rms_force_tol: rms_f,
            max_disp_tol: max_d,
            rms_disp_tol: rms_d,
            initial_trust_radius_bohr: 0.25,
            max_trust_radius_bohr: 0.50,
            algorithm: OptAlgorithm::TrustRadiusBfgs,
        }
    }

    #[must_use]
    pub fn with_algorithm(mut self, algorithm: OptAlgorithm) -> Self {
        self.algorithm = algorithm;
        self
    }
}

impl Default for OptConfig {
    fn default() -> Self {
        Self::from_preset(OptThresholdPreset::Normal)
    }
}

/// Summary of one geometry optimization step.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OptStepRecord {
    pub step: usize,
    pub energy_ha: f64,
    pub max_force: f64,
    pub rms_force: f64,
    pub max_disp: f64,
    pub rms_disp: f64,
    pub converged: bool,
    pub coords_bohr: Vec<[f64; 3]>,
}

/// Output of a completed geometry optimization run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OptResult {
    pub final_molecule: Molecule,
    pub final_energy_ha: f64,
    pub final_gradient: NuclearGradient,
    pub converged: bool,
    pub steps: Vec<OptStepRecord>,
}

/// Run trust-radius BFGS optimization in translational/rotational-projected Cartesian coordinates.
pub fn optimize_geometry<F, G>(
    initial: &Molecule,
    config: &OptConfig,
    mut eval_energy_grad: F,
    mut on_step: G,
) -> Result<OptResult>
where
    F: FnMut(&Molecule) -> Result<(f64, NuclearGradient)>,
    G: FnMut(&OptStepRecord),
{
    initial.validate()?;
    let n_atoms = initial.atoms.len();
    let n_dim = 3 * n_atoms;

    let (mut energy, mut grad) = eval_energy_grad(initial)?;
    let mut current_mol = initial.clone();
    let mut x = coords_vec(&current_mol);

    if n_atoms <= 1 {
        let rec = OptStepRecord {
            step: 1,
            energy_ha: energy,
            max_force: 0.0,
            rms_force: 0.0,
            max_disp: 0.0,
            rms_disp: 0.0,
            converged: true,
            coords_bohr: atom_coords_slice(&current_mol),
        };
        on_step(&rec);
        return Ok(OptResult {
            final_molecule: current_mol,
            final_energy_ha: energy,
            final_gradient: grad,
            converged: true,
            steps: vec![rec],
        });
    }

    // Initialize isotropic positive-definite model Hessian H = 0.5 I
    let mut hess = vec![0.0; n_dim * n_dim];
    for i in 0..n_dim {
        hess[i * n_dim + i] = 0.5;
    }

    let mut trust_radius = config.initial_trust_radius_bohr;
    let mut steps = Vec::new();
    let mut g_vec = project_gradient(&current_mol, &grad);
    let mut kriging = GradientEnhancedKriging::default();
    if config.algorithm == OptAlgorithm::MlKrigingBfgs {
        kriging.push_observation(x.clone(), energy, g_vec.clone());
    }

    for step_idx in 1..=config.max_steps {
        let (max_f, rms_f) = force_norms(&g_vec);
        if max_f < config.max_force_tol && rms_f < config.rms_force_tol && step_idx == 1 {
            // Check if already at stationary point on step 1 with tiny forces
            let rec = OptStepRecord {
                step: step_idx,
                energy_ha: energy,
                max_force: max_f,
                rms_force: rms_f,
                max_disp: 0.0,
                rms_disp: 0.0,
                converged: true,
                coords_bohr: atom_coords_slice(&current_mol),
            };
            on_step(&rec);
            steps.push(rec);
            return Ok(OptResult {
                final_molecule: current_mol,
                final_energy_ha: energy,
                final_gradient: grad,
                converged: true,
                steps,
            });
        }

        // Compute vibrational subspace projected Newton / Levenberg-Marquardt trust-radius step
        let proj = vibrational_projector(&current_mol)?;
        let (mut dx, mut pred_drop) = compute_projected_step(&hess, &proj, &g_vec, trust_radius)?;
        if config.algorithm == OptAlgorithm::MlKrigingBfgs
            && let Some(dx_ml) = kriging.propose_step(&x, energy, &g_vec, &proj, trust_radius)
        {
            // Blend Kriging surrogate trial step with BFGS curvature direction
            let mut blended = vec![0.0_f64; n_dim];
            for d in 0..n_dim {
                blended[d] = 0.5 * dx_ml[d] + 0.5 * dx[d];
            }
            let b_dot_g: f64 = blended.iter().zip(g_vec.iter()).map(|(a, b)| a * b).sum();
            if b_dot_g < -1.0e-10 {
                dx = blended;
                pred_drop = (-b_dot_g).max(pred_drop);
            }
        }

        // Line/trust-radius backtracking if step raises energy significantly
        let mut accepted = false;
        let mut next_mol = current_mol.clone();
        let mut next_energy = energy;
        let mut next_grad = grad.clone();
        let mut next_g_vec = g_vec.clone();
        let mut next_x = x.clone();

        for _attempt in 0..8 {
            next_x = x
                .iter()
                .zip(dx.iter())
                .map(|(&xi, &dxi)| xi + dxi)
                .collect();
            next_mol = molecule_with_coords(&current_mol, &next_x)?;
            let (e_try, g_try) = eval_energy_grad(&next_mol)?;
            next_grad = g_try;
            next_energy = e_try;
            next_g_vec = project_gradient(&next_mol, &next_grad);

            let actual_drop = energy - e_try;
            if actual_drop >= -1.0e-9 || norm(&dx) < 1.0e-7 {
                // Adjust trust radius
                if pred_drop > 1.0e-12 {
                    let rho = actual_drop / pred_drop;
                    if rho > 0.75 && (norm(&dx) - trust_radius).abs() < 1.0e-4 {
                        trust_radius = (trust_radius * 1.5).min(config.max_trust_radius_bohr);
                    } else if rho < 0.25 {
                        trust_radius = (trust_radius * 0.5).max(1.0e-3);
                    }
                }
                accepted = true;
                break;
            }
            trust_radius = (trust_radius * 0.4).max(1.0e-4);
            let (dx_new, pred_new) = compute_projected_step(&hess, &proj, &g_vec, trust_radius)?;
            dx = dx_new;
            pred_drop = pred_new;
        }

        if !accepted {
            return Err(EngineError::Numerical(format!(
                "geometry optimizer failed to find a descent step at cycle {step_idx}"
            )));
        }

        // Damped BFGS Hessian update
        let s: Vec<f64> = next_x.iter().zip(x.iter()).map(|(&a, &b)| a - b).collect();
        let y: Vec<f64> = next_g_vec
            .iter()
            .zip(g_vec.iter())
            .map(|(&a, &b)| a - b)
            .collect();
        damped_bfgs_update(&mut hess, &s, &y);

        let (max_d, rms_d) = force_norms(&s);
        let (next_max_f, next_rms_f) = force_norms(&next_g_vec);
        let converged = next_max_f < config.max_force_tol
            && next_rms_f < config.rms_force_tol
            && max_d < config.max_disp_tol
            && rms_d < config.rms_disp_tol;

        x = next_x;
        current_mol = next_mol;
        energy = next_energy;
        grad = next_grad;
        g_vec = next_g_vec;
        if config.algorithm == OptAlgorithm::MlKrigingBfgs {
            kriging.push_observation(x.clone(), energy, g_vec.clone());
        }

        let rec = OptStepRecord {
            step: step_idx,
            energy_ha: energy,
            max_force: next_max_f,
            rms_force: next_rms_f,
            max_disp: max_d,
            rms_disp: rms_d,
            converged,
            coords_bohr: atom_coords_slice(&current_mol),
        };
        on_step(&rec);
        steps.push(rec);

        if converged {
            return Ok(OptResult {
                final_molecule: current_mol,
                final_energy_ha: energy,
                final_gradient: grad,
                converged: true,
                steps,
            });
        }
    }

    Ok(OptResult {
        final_molecule: current_mol,
        final_energy_ha: energy,
        final_gradient: grad,
        converged: false,
        steps,
    })
}

fn coords_vec(mol: &Molecule) -> Vec<f64> {
    let mut v = Vec::with_capacity(mol.atoms.len() * 3);
    for a in &mol.atoms {
        v.extend_from_slice(&a.position_bohr.0);
    }
    v
}

fn atom_coords_slice(mol: &Molecule) -> Vec<[f64; 3]> {
    mol.atoms.iter().map(|a| a.position_bohr.0).collect()
}

fn molecule_with_coords(template: &Molecule, x: &[f64]) -> Result<Molecule> {
    let atoms: Vec<Atom> = template
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| Atom {
            element: a.element,
            nuclear_charge: a.nuclear_charge,
            position_bohr: Bohr3([x[3 * i], x[3 * i + 1], x[3 * i + 2]]),
            mass_amu: a.mass_amu,
            frozen: a.frozen,
        })
        .collect();
    Molecule::new(
        template.name.clone(),
        atoms,
        template.charge,
        template.multiplicity,
    )
}

fn grad_to_vec(grad: &NuclearGradient) -> Vec<f64> {
    let mut v = Vec::with_capacity(grad.gradient_ha_per_bohr.len() * 3);
    for g in &grad.gradient_ha_per_bohr {
        v.extend_from_slice(g);
    }
    v
}

/// Build projector $P_{\text{vib}} = I - T T^T$ onto internal vibrational subspace
/// (orthogonalizing translational and infinitesimal rotational modes at current geometry).
pub fn vibrational_projector(mol: &Molecule) -> Result<Matrix64> {
    let n_atoms = mol.atoms.len();
    let n_dim = 3 * n_atoms;

    // Unweighted geometric center (sufficient to project Cartesian gradient & displacement cleanly)
    let mut center = [0.0; 3];
    for a in &mol.atoms {
        for q in 0..3 {
            center[q] += a.position_bohr.0[q];
        }
    }
    for c in &mut center {
        *c /= n_atoms as f64;
    }

    let mut basis_tr: Vec<Vec<f64>> = Vec::with_capacity(6);
    // 3 Translations
    for q in 0..3 {
        let mut t = vec![0.0; n_dim];
        for i in 0..n_atoms {
            t[3 * i + q] = 1.0;
        }
        basis_tr.push(t);
    }
    // 3 Infinitesimal rotations around x, y, z: delta r_i = omega x (r_i - center)
    for axis in 0..3 {
        let mut r = vec![0.0; n_dim];
        for (i, atom) in mol.atoms.iter().enumerate() {
            let p = [
                atom.position_bohr.0[0] - center[0],
                atom.position_bohr.0[1] - center[1],
                atom.position_bohr.0[2] - center[2],
            ];
            match axis {
                0 => {
                    r[3 * i + 1] = -p[2];
                    r[3 * i + 2] = p[1];
                }
                1 => {
                    r[3 * i] = p[2];
                    r[3 * i + 2] = -p[0];
                }
                _ => {
                    r[3 * i] = -p[1];
                    r[3 * i + 1] = p[0];
                }
            }
        }
        basis_tr.push(r);
    }

    // Modified Gram-Schmidt to obtain orthonormal translational/rotational modes
    let mut ortho: Vec<Vec<f64>> = Vec::new();
    for mut v in basis_tr {
        for u in &ortho {
            let dot = v.iter().zip(u.iter()).map(|(&a, &b)| a * b).sum::<f64>();
            for (vi, &ui) in v.iter_mut().zip(u.iter()) {
                *vi -= dot * ui;
            }
        }
        let nrm = norm(&v);
        if nrm > 1.0e-10 {
            for vi in &mut v {
                *vi /= nrm;
            }
            ortho.push(v);
        }
    }

    let mut proj = Matrix64::zeros(n_dim, n_dim);
    for i in 0..n_dim {
        proj.set(i, i, 1.0);
    }
    for u in &ortho {
        for i in 0..n_dim {
            for j in 0..n_dim {
                proj.set(i, j, proj.get(i, j) - u[i] * u[j]);
            }
        }
    }
    Ok(proj)
}

fn project_gradient(mol: &Molecule, grad: &NuclearGradient) -> Vec<f64> {
    let raw = grad_to_vec(grad);
    let Ok(proj) = vibrational_projector(mol) else {
        return raw;
    };
    let n = raw.len();
    let mut out = vec![0.0; n];
    for (i, out_i) in out.iter_mut().enumerate() {
        let mut acc = 0.0;
        for (j, &rj) in raw.iter().enumerate() {
            acc += proj.get(i, j) * rj;
        }
        *out_i = acc;
    }
    out
}

pub(crate) fn compute_projected_step(
    hess: &[f64],
    proj: &Matrix64,
    g_vec: &[f64],
    trust_radius: f64,
) -> Result<(Vec<f64>, f64)> {
    let n = g_vec.len();
    let h_mat = Matrix64::from_row_major(n, n, hess)?;
    // Symmetrize H_vib = P H P
    let h_vib = proj.matmul(&h_mat)?.matmul(proj)?;
    let eig = h_vib.symmetric_eigh()?;

    // Decompose g in H_vib eigenbasis; discard nullspace (modes where ||P u_k|| < 0.5)
    let mut coeffs = Vec::with_capacity(n);
    for k in 0..n {
        let mut u_dot_pu = 0.0;
        let mut g_proj = 0.0;
        for (i, &gi) in g_vec.iter().enumerate() {
            let u_i = eig.eigenvectors.get(i, k);
            let mut pu_i = 0.0;
            for j in 0..n {
                pu_i += proj.get(i, j) * eig.eigenvectors.get(j, k);
            }
            u_dot_pu += u_i * pu_i;
            g_proj += u_i * gi;
        }
        if u_dot_pu > 0.5 {
            coeffs.push((k, eig.eigenvalues[k], g_proj));
        }
    }

    // Find Levenberg-Marquardt damping lambda >= max(0, -lambda_min + 1e-4)
    let min_ev = coeffs
        .iter()
        .map(|&(_, ev, _)| ev)
        .fold(f64::INFINITY, f64::min);
    let lam_min = if min_ev < 1.0e-4 {
        -min_ev + 1.0e-4
    } else {
        0.0
    };

    let step_for_lam = |lam: f64| -> Vec<f64> {
        let mut s = vec![0.0; n];
        for &(k, ev, gk) in &coeffs {
            let scale = -gk / (ev + lam);
            for (i, si) in s.iter_mut().enumerate() {
                *si += scale * eig.eigenvectors.get(i, k);
            }
        }
        s
    };

    let mut dx = step_for_lam(lam_min);
    if norm(&dx) > trust_radius {
        let mut lo = lam_min;
        let mut hi = lam_min + 1.0;
        while norm(&step_for_lam(hi)) > trust_radius {
            hi *= 2.0;
            if hi > 1.0e12 {
                break;
            }
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if norm(&step_for_lam(mid)) > trust_radius {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        dx = step_for_lam(hi);
    }

    // Predicted quadratic energy decrease: -g^T dx - 0.5 dx^T H dx
    let mut g_dot_dx = 0.0;
    let mut dx_h_dx = 0.0;
    for i in 0..n {
        g_dot_dx += g_vec[i] * dx[i];
        let mut row_dot = 0.0;
        for j in 0..n {
            row_dot += hess[i * n + j] * dx[j];
        }
        dx_h_dx += dx[i] * row_dot;
    }
    let pred_drop = -(g_dot_dx + 0.5 * dx_h_dx);
    Ok((dx, pred_drop))
}

fn damped_bfgs_update(hess: &mut [f64], s: &[f64], y: &[f64]) {
    let n = s.len();
    let s_norm = norm(s);
    if s_norm < 1.0e-12 {
        return;
    }
    let mut hs = vec![0.0; n];
    for i in 0..n {
        let mut acc = 0.0;
        for j in 0..n {
            acc += hess[i * n + j] * s[j];
        }
        hs[i] = acc;
    }
    let shs: f64 = s.iter().zip(hs.iter()).map(|(&a, &b)| a * b).sum();
    if shs <= 1.0e-14 {
        return;
    }
    let sy: f64 = s.iter().zip(y.iter()).map(|(&a, &b)| a * b).sum();

    // Powell damping if curvature condition is weak/negative
    let theta = if sy >= 0.2 * shs {
        1.0
    } else {
        (0.8 * shs) / (shs - sy)
    };
    let r: Vec<f64> = (0..n)
        .map(|i| theta * y[i] + (1.0 - theta) * hs[i])
        .collect();
    let sr: f64 = s.iter().zip(r.iter()).map(|(&a, &b)| a * b).sum();
    if sr <= 1.0e-14 {
        return;
    }

    for i in 0..n {
        for j in 0..n {
            hess[i * n + j] += (r[i] * r[j]) / sr - (hs[i] * hs[j]) / shs;
        }
    }
}

fn force_norms(v: &[f64]) -> (f64, f64) {
    let max_val = v.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
    let sum_sq: f64 = v.iter().map(|&x| x * x).sum();
    let rms = (sum_sq / v.len().max(1) as f64).sqrt();
    (max_val, rms)
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|&x| x * x).sum::<f64>().sqrt()
}
