//! Reaction-path and constrained geometry drivers:
//! - `ModRedundant` internal-coordinate constrained optimization
//! - Rigid and relaxed internal coordinate `Scan`
//! - Transition-state optimization `Opt=TS` (P-RFO + Bofill Hessian updates) and `QST2`/`QST3`
//! - Gonzalez-Schlegel mass-weighted Intrinsic Reaction Coordinate (`IRC`)

use linear_algebra::Matrix64;
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, EngineError, Result};
use serde::{Deserialize, Serialize};

use crate::internals::{
    InternalPrimitive, ModRedundantAction, ModRedundantSpec, build_redundant_internals,
    evaluate_internals_and_b, internal_diff, step_internals_to_cartesian,
    wilson_generalized_inverse,
};
use crate::{NuclearGradient, OptConfig, OptResult, OptStepRecord, vibrational_projector};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ScanMode {
    Rigid,
    Relaxed,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScanPoint {
    pub step: usize,
    pub parameter_values_au: Vec<f64>,
    pub energy_ha: f64,
    pub max_force: f64,
    pub rms_force: f64,
    pub converged: bool,
    pub coords_bohr: Vec<[f64; 3]>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScanResult {
    pub mode: ScanMode,
    pub scanned_primitives: Vec<InternalPrimitive>,
    pub points: Vec<ScanPoint>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TsOptResult {
    pub final_molecule: Molecule,
    pub final_energy_ha: f64,
    pub final_gradient: NuclearGradient,
    pub n_negative_eigenvalues: usize,
    pub ts_frequency_eigenvalue_ha_bohr2: f64,
    pub converged: bool,
    pub steps: Vec<OptStepRecord>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum IrcDirection {
    Both,
    Forward,
    Reverse,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IrcPoint {
    pub step_index: isize,
    pub reaction_coord_amu_sqrt_bohr: f64,
    pub energy_ha: f64,
    pub max_force: f64,
    pub rms_force: f64,
    pub coords_bohr: Vec<[f64; 3]>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IrcResult {
    pub ts_energy_ha: f64,
    pub step_size_amu_sqrt_bohr: f64,
    pub points: Vec<IrcPoint>,
    pub forward_converged: bool,
    pub reverse_converged: bool,
}

/// Optimize geometry while keeping all `ModRedundantAction::Freeze` and `Scan` internal
/// coordinates fixed at their current values (plus any Cartesian-frozen atoms).
pub fn optimize_mod_redundant<F>(
    molecule: &Molecule,
    mods: &[ModRedundantSpec],
    config: &OptConfig,
    mut eval_energy_grad: F,
    mut on_step: impl FnMut(&OptStepRecord),
) -> Result<OptResult>
where
    F: FnMut(&Molecule) -> Result<(f64, NuclearGradient)>,
{
    let (primitives, frozen_indices) = build_redundant_internals(molecule, mods);
    if frozen_indices.is_empty() {
        return crate::optimize_geometry(molecule, config, eval_energy_grad, on_step);
    }

    let (q_ref, _) = evaluate_internals_and_b(molecule, &primitives);
    let q_frozen_targets: Vec<(usize, f64)> = frozen_indices
        .iter()
        .map(|&idx| (idx, q_ref[idx]))
        .collect();

    let n_atoms = molecule.atoms.len();
    let n_dim = 3 * n_atoms;
    let mut current_mol = molecule.clone();
    let mut x = coords_vec(&current_mol);
    let (mut energy, mut grad) = eval_energy_grad(&current_mol)?;

    let mut hess = vec![0.0_f64; n_dim * n_dim];
    for i in 0..n_dim {
        hess[i * n_dim + i] = 0.5;
    }

    let mut trust_radius = config.initial_trust_radius_bohr;
    let mut steps = Vec::new();

    for step_idx in 0..=config.max_steps {
        let proj = constrained_projector(&current_mol, &primitives, &frozen_indices)?;
        let g_raw = grad_to_vec(&grad);
        let g_proj = matvec(&proj, &g_raw, n_dim);
        let (max_f, rms_f) = norms(&g_proj);

        if max_f < config.max_force_tol && rms_f < config.rms_force_tol {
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
        if step_idx == config.max_steps {
            break;
        }

        let (mut dx, mut pred_drop) =
            crate::compute_projected_step(&hess, &proj, &g_proj, trust_radius)?;

        let mut accepted = None;
        for _ in 0..8 {
            let trial_x: Vec<f64> = x.iter().zip(&dx).map(|(xi, dxi)| xi + dxi).collect();
            let mut trial_mol = molecule_with_coords(&current_mol, &trial_x)?;
            // Project back onto exact frozen internal constraint manifold
            trial_mol = enforce_frozen_internals(&trial_mol, &primitives, &q_frozen_targets)?;
            let (e_try, g_try) = eval_energy_grad(&trial_mol)?;
            if e_try <= energy + 1.0e-7 || vec_norm(&dx) < 1.0e-6 {
                let actual_drop = energy - e_try;
                if pred_drop > 1.0e-12 {
                    let rho = actual_drop / pred_drop;
                    if rho > 0.75 && (vec_norm(&dx) - trust_radius).abs() < 1.0e-4 {
                        trust_radius = (trust_radius * 1.5).min(config.max_trust_radius_bohr);
                    } else if rho < 0.25 {
                        trust_radius = (trust_radius * 0.5).max(1.0e-3);
                    }
                }
                accepted = Some((trial_mol, e_try, g_try));
                break;
            }
            trust_radius = (trust_radius * 0.4).max(1.0e-4);
            let (dx_new, pred_new) =
                crate::compute_projected_step(&hess, &proj, &g_proj, trust_radius)?;
            dx = dx_new;
            pred_drop = pred_new;
        }

        let (next_mol, next_energy, next_grad) = match accepted {
            Some(v) => v,
            None => break,
        };
        let next_x = coords_vec(&next_mol);
        let next_proj = constrained_projector(&next_mol, &primitives, &frozen_indices)?;
        let next_g_raw = grad_to_vec(&next_grad);
        let next_g_proj = matvec(&next_proj, &next_g_raw, n_dim);

        let s: Vec<f64> = next_x.iter().zip(&x).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = next_g_proj
            .iter()
            .zip(&g_proj)
            .map(|(a, b)| a - b)
            .collect();
        damped_bfgs(&mut hess, &s, &y);

        let (max_d, rms_d) = norms(&s);
        let (next_max_f, next_rms_f) = norms(&next_g_proj);
        let conv = next_max_f < config.max_force_tol
            && next_rms_f < config.rms_force_tol
            && max_d < config.max_disp_tol
            && rms_d < config.rms_disp_tol;

        let rec = OptStepRecord {
            step: step_idx + 1,
            energy_ha: next_energy,
            max_force: next_max_f,
            rms_force: next_rms_f,
            max_disp: max_d,
            rms_disp: rms_d,
            converged: conv,
            coords_bohr: atom_coords_slice(&next_mol),
        };
        on_step(&rec);
        steps.push(rec);

        current_mol = next_mol;
        x = next_x;
        energy = next_energy;
        grad = next_grad;

        if conv {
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

/// Perform a rigid or relaxed potential energy surface scan along all `ModRedundantAction::Scan`
/// coordinates in `mods` (supports 1D or simultaneous multi-coordinate stepped scans).
pub fn run_coordinate_scan<F>(
    molecule: &Molecule,
    mods: &[ModRedundantSpec],
    mode: ScanMode,
    opt_config: &OptConfig,
    mut eval_energy_grad: F,
) -> Result<ScanResult>
where
    F: FnMut(&Molecule) -> Result<(f64, NuclearGradient)>,
{
    let mut scan_prims = Vec::new();
    let mut max_steps = 0usize;
    let mut step_sizes = Vec::new();
    for m in mods {
        if let ModRedundantAction::Scan {
            n_steps,
            step_size_au,
        } = m.action
        {
            scan_prims.push(m.primitive.canonical());
            step_sizes.push(step_size_au);
            max_steps = max_steps.max(n_steps);
        }
    }
    if scan_prims.is_empty() {
        return Err(EngineError::Numerical(
            "Coordinate scan requested without any Scan coordinates".into(),
        ));
    }

    let (all_prims, _) = build_redundant_internals(molecule, mods);
    let scan_indices: Vec<usize> = scan_prims
        .iter()
        .map(|sp| {
            all_prims
                .iter()
                .position(|p| p == sp)
                .ok_or_else(|| EngineError::Numerical("Scan coordinate missing".into()))
        })
        .collect::<Result<Vec<_>>>()?;

    let mut cur_mol = molecule.clone();
    let mut points = Vec::with_capacity(max_steps + 1);

    for step in 0..=max_steps {
        if step > 0 {
            let mut dq = vec![0.0; all_prims.len()];
            for (&idx, &d_au) in scan_indices.iter().zip(&step_sizes) {
                dq[idx] = d_au;
            }
            cur_mol = step_internals_to_cartesian(&cur_mol, &all_prims, &dq)?;
        }

        let (energy, grad, converged) = match mode {
            ScanMode::Rigid => {
                let (e, g) = eval_energy_grad(&cur_mol)?;
                (e, g, true)
            }
            ScanMode::Relaxed => {
                let res = optimize_mod_redundant(
                    &cur_mol,
                    mods,
                    opt_config,
                    &mut eval_energy_grad,
                    |_| {},
                )?;
                cur_mol = res.final_molecule.clone();
                (res.final_energy_ha, res.final_gradient, res.converged)
            }
        };

        let (q_now, _) = evaluate_internals_and_b(&cur_mol, &all_prims);
        let param_vals: Vec<f64> = scan_indices.iter().map(|&idx| q_now[idx]).collect();
        let proj = vibrational_projector(&cur_mol)?;
        let g_proj = matvec(&proj, &grad_to_vec(&grad), cur_mol.atoms.len() * 3);
        let (max_f, rms_f) = norms(&g_proj);

        points.push(ScanPoint {
            step,
            parameter_values_au: param_vals,
            energy_ha: energy,
            max_force: max_f,
            rms_force: rms_f,
            converged,
            coords_bohr: atom_coords_slice(&cur_mol),
        });
    }

    Ok(ScanResult {
        mode,
        scanned_primitives: scan_prims,
        points,
    })
}

/// Generate a synchronous transit TS initial guess from reactant & product geometries (`QST2`)
/// or with an optional third guess geometry (`QST3`) in redundant internal coordinates.
pub fn qst_initial_guess<F>(
    reactant: &Molecule,
    product: &Molecule,
    ts_hint: Option<&Molecule>,
    n_grid: usize,
    mut eval_energy_grad: F,
) -> Result<(Molecule, Option<Vec<f64>>)>
where
    F: FnMut(&Molecule) -> Result<(f64, NuclearGradient)>,
{
    if reactant.atoms.len() != product.atoms.len() {
        return Err(EngineError::InvalidGeometry(
            "QST2/QST3 reactant and product must have identical atom counts".into(),
        ));
    }
    let (prims, _) = build_redundant_internals(reactant, &[]);
    let (q_r, _) = evaluate_internals_and_b(reactant, &prims);
    let (q_p, _) = evaluate_internals_and_b(product, &prims);
    let dq_rp = internal_diff(&prims, &q_p, &q_r);

    let grid_pts = n_grid.max(5);
    let mut best_e = f64::NEG_INFINITY;
    let mut best_mol = ts_hint.cloned().unwrap_or_else(|| reactant.clone());
    let mut best_tangent: Option<Vec<f64>> = None;

    if let Some(hint) = ts_hint {
        // QST3 quadratic synchronous transit: q(s) = (1-s) q_R + s q_P + 4 s (1-s) (q_TS - 0.5*(q_R + q_P))
        let (q_h, _) = evaluate_internals_and_b(hint, &prims);
        let q_mid: Vec<f64> = q_r.iter().zip(&dq_rp).map(|(&r, &d)| r + 0.5 * d).collect();
        let dev = internal_diff(&prims, &q_h, &q_mid);
        let mut prev_mol = reactant.clone();
        for k in 1..grid_pts {
            let s = k as f64 / grid_pts as f64;
            let (q_prev, _) = evaluate_internals_and_b(&prev_mol, &prims);
            let q_s: Vec<f64> = (0..prims.len())
                .map(|i| q_r[i] + s * dq_rp[i] + 4.0 * s * (1.0 - s) * dev[i])
                .collect();
            let dq = internal_diff(&prims, &q_s, &q_prev);
            let m_k = step_internals_to_cartesian(&prev_mol, &prims, &dq)?;
            let (e_k, _) = eval_energy_grad(&m_k)?;
            if e_k > best_e {
                best_e = e_k;
                best_mol = m_k.clone();
                let mut tang: Vec<f64> = coords_vec(&m_k)
                    .iter()
                    .zip(&coords_vec(&prev_mol))
                    .map(|(a, b)| a - b)
                    .collect();
                let tn = vec_norm(&tang);
                if tn > 1.0e-12 {
                    for v in &mut tang {
                        *v /= tn;
                    }
                    best_tangent = Some(tang);
                }
            }
            prev_mol = m_k;
        }
    } else {
        // QST2 linear synchronous transit (LST)
        let mut prev_mol = reactant.clone();
        for k in 1..grid_pts {
            let s = k as f64 / grid_pts as f64;
            let dq_step: Vec<f64> = dq_rp.iter().map(|&d| d / grid_pts as f64).collect();
            let m_k = step_internals_to_cartesian(&prev_mol, &prims, &dq_step)?;
            let (e_k, _) = eval_energy_grad(&m_k)?;
            let _ = s;
            if e_k > best_e {
                best_e = e_k;
                best_mol = m_k.clone();
                let mut tang: Vec<f64> = coords_vec(&m_k)
                    .iter()
                    .zip(&coords_vec(&prev_mol))
                    .map(|(a, b)| a - b)
                    .collect();
                let tn = vec_norm(&tang);
                if tn > 1.0e-12 {
                    for v in &mut tang {
                        *v /= tn;
                    }
                    best_tangent = Some(tang);
                }
            }
            prev_mol = m_k;
        }
    }

    Ok((best_mol, best_tangent))
}

/// Optimize a first-order saddle point (`Opt=TS`) using exact initial FD Hessian (from analytic gradients),
/// Bofill symmetric Hessian updates, and Partitioned Rational Function Optimization (P-RFO).
pub fn optimize_ts<F>(
    molecule: &Molecule,
    config: &OptConfig,
    preferred_mode_tangent: Option<&[f64]>,
    mut eval_energy_grad: F,
    mut on_step: impl FnMut(&OptStepRecord),
) -> Result<TsOptResult>
where
    F: FnMut(&Molecule) -> Result<(f64, NuclearGradient)>,
{
    let n_atoms = molecule.atoms.len();
    let n_dim = 3 * n_atoms;
    let mut current_mol = molecule.clone();
    let mut x = coords_vec(&current_mol);
    let (mut energy, mut grad) = eval_energy_grad(&current_mol)?;

    // Build initial Hessian by central FD of analytical gradients
    let mut hess = compute_fd_hessian_from_grad(&current_mol, 5.0e-3, &mut eval_energy_grad)?;
    let mut mode_track = preferred_mode_tangent.map(|v| v.to_vec());

    let mut steps = Vec::new();
    let mut trust_radius = config.initial_trust_radius_bohr.min(0.25);

    for step_idx in 0..=config.max_steps {
        let proj = vibrational_projector(&current_mol)?;
        let g_vec = project_gradient(&current_mol, &grad);
        let (max_f, rms_f) = norms(&g_vec);

        let (n_neg, lowest_vib_ev) = count_negative_vibrational_modes(&hess, &proj)?;
        if max_f < config.max_force_tol && rms_f < config.rms_force_tol && n_neg == 1 {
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
            return Ok(TsOptResult {
                final_molecule: current_mol,
                final_energy_ha: energy,
                final_gradient: grad,
                n_negative_eigenvalues: n_neg,
                ts_frequency_eigenvalue_ha_bohr2: lowest_vib_ev,
                converged: true,
                steps,
            });
        }
        if step_idx == config.max_steps {
            return Ok(TsOptResult {
                final_molecule: current_mol,
                final_energy_ha: energy,
                final_gradient: grad,
                n_negative_eigenvalues: n_neg,
                ts_frequency_eigenvalue_ha_bohr2: lowest_vib_ev,
                converged: false,
                steps,
            });
        }

        let (dx, chosen_mode) =
            compute_prfo_step(&hess, &proj, &g_vec, trust_radius, mode_track.as_deref())?;
        mode_track = Some(chosen_mode);

        let next_x: Vec<f64> = x.iter().zip(&dx).map(|(a, b)| a + b).collect();
        let next_mol = molecule_with_coords(&current_mol, &next_x)?;
        let (next_e, next_grad) = eval_energy_grad(&next_mol)?;
        let next_g_vec = project_gradient(&next_mol, &next_grad);

        let s: Vec<f64> = next_x.iter().zip(&x).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = next_g_vec.iter().zip(&g_vec).map(|(a, b)| a - b).collect();
        bofill_hessian_update(&mut hess, &s, &y);

        // Adaptive trust radius
        let (max_d, rms_d) = norms(&s);
        let (next_max_f, next_rms_f) = norms(&next_g_vec);
        if next_rms_f > rms_f * 1.5 && trust_radius > 0.02 {
            trust_radius = (trust_radius * 0.6).max(0.01);
        } else if next_rms_f < rms_f * 0.85 {
            trust_radius = (trust_radius * 1.2).min(0.3);
        }

        let (next_n_neg, next_low_ev) = count_negative_vibrational_modes(&hess, &proj)?;
        let conv = next_max_f < config.max_force_tol
            && next_rms_f < config.rms_force_tol
            && max_d < config.max_disp_tol
            && rms_d < config.rms_disp_tol
            && next_n_neg == 1;

        let rec = OptStepRecord {
            step: step_idx + 1,
            energy_ha: next_energy_or(&next_e),
            max_force: next_max_f,
            rms_force: next_rms_f,
            max_disp: max_d,
            rms_disp: rms_d,
            converged: conv,
            coords_bohr: atom_coords_slice(&next_mol),
        };
        on_step(&rec);
        steps.push(rec);

        current_mol = next_mol;
        x = next_x;
        energy = next_e;
        grad = next_grad;

        if conv {
            return Ok(TsOptResult {
                final_molecule: current_mol,
                final_energy_ha: energy,
                final_gradient: grad,
                n_negative_eigenvalues: next_n_neg,
                ts_frequency_eigenvalue_ha_bohr2: next_low_ev,
                converged: true,
                steps,
            });
        }
        let _ = n_dim;
    }

    Err(EngineError::Numerical("TS loop exited unexpectedly".into()))
}

fn next_energy_or(e: &f64) -> f64 {
    *e
}

/// Run Gonzalez-Schlegel mass-weighted Intrinsic Reaction Coordinate (`IRC`) starting from a TS.
pub fn run_irc<F>(
    ts_molecule: &Molecule,
    direction: IrcDirection,
    max_points_per_side: usize,
    step_size_amu_sqrt_bohr: f64,
    mut eval_energy_grad: F,
) -> Result<IrcResult>
where
    F: FnMut(&Molecule) -> Result<(f64, NuclearGradient)>,
{
    let n_atoms = ts_molecule.atoms.len();
    let n_dim = 3 * n_atoms;
    let inv_sqrt_m: Vec<f64> = ts_molecule
        .atoms
        .iter()
        .flat_map(|a| {
            let im = 1.0 / a.mass_amu.max(1.0).sqrt();
            [im, im, im]
        })
        .collect();
    let sqrt_m: Vec<f64> = inv_sqrt_m.iter().map(|&im| 1.0 / im).collect();

    let (ts_energy, ts_grad) = eval_energy_grad(ts_molecule)?;
    let hess = compute_fd_hessian_from_grad(ts_molecule, 5.0e-3, &mut eval_energy_grad)?;

    // Mass-weight Hessian & extract imaginary-frequency normal mode
    let mut mw_hess = Matrix64::zeros(n_dim, n_dim);
    for i in 0..n_dim {
        for j in 0..n_dim {
            mw_hess.set(i, j, inv_sqrt_m[i] * hess[i * n_dim + j] * inv_sqrt_m[j]);
        }
    }
    let proj = vibrational_projector(ts_molecule)?;
    let h_proj = proj.matmul(&mw_hess)?.matmul(&proj)?;
    let eig = h_proj.symmetric_eigh()?;
    let (ts_mode_idx, &min_ev) = eig
        .eigenvalues
        .iter()
        .enumerate()
        .min_by(|a, b| a.1.partial_cmp(b.1).unwrap_or(std::cmp::Ordering::Equal))
        .ok_or_else(|| EngineError::Numerical("Empty Hessian eigenspectrum".into()))?;
    if min_ev >= -1.0e-6 {
        return Err(EngineError::Numerical(format!(
            "IRC requires a transition state with a negative Hessian mode (min eigenvalue = {min_ev:.3e})"
        )));
    }
    let mut ts_vec: Vec<f64> = (0..n_dim)
        .map(|i| eig.eigenvectors.get(i, ts_mode_idx))
        .collect();
    let tv_norm = vec_norm(&ts_vec).max(1.0e-12);
    for v in &mut ts_vec {
        *v /= tv_norm;
    }

    let ts_g = grad_to_vec(&ts_grad);
    let (ts_max_f, ts_rms_f) = norms(&ts_g);

    let follow_branch = |sign: f64, eval_fn: &mut F| -> Result<(Vec<IrcPoint>, bool)> {
        let mut branch = Vec::new();
        let half_s = 0.5 * step_size_amu_sqrt_bohr;
        let q_ts: Vec<f64> = coords_vec(ts_molecule)
            .iter()
            .zip(&sqrt_m)
            .map(|(&x, &sm)| x * sm)
            .collect();
        let mut q_cur = q_ts.clone();
        let mut cur_e = ts_energy;
        let mut init_dir: Vec<f64> = ts_vec.iter().map(|&v| sign * v).collect();
        let mut conv_min = false;

        for step_k in 1..=max_points_per_side {
            // Pivot point q* = q_cur + 0.5 * ds * dir
            let q_pivot: Vec<f64> = q_cur
                .iter()
                .zip(&init_dir)
                .map(|(&q, &d)| q + half_s * d)
                .collect();
            // Initial point on hypersphere of radius half_s around pivot: q_0 = q_pivot + 0.5 * ds * dir
            let mut q_sphere: Vec<f64> = q_pivot
                .iter()
                .zip(&init_dir)
                .map(|(&qp, &d)| qp + half_s * d)
                .collect();

            // Constrained sphere minimization (12 projected Barzilai-Borwein / steepest-tangent steps)
            let mut e_best = cur_e;
            let mut g_best_mw = vec![0.0; n_dim];
            for _micro in 0..12 {
                let x_try: Vec<f64> = q_sphere
                    .iter()
                    .zip(&inv_sqrt_m)
                    .map(|(q, im)| q * im)
                    .collect();
                let mol_try = molecule_with_coords(ts_molecule, &x_try)?;
                let (e_try, grad_try) = eval_fn(&mol_try)?;
                let g_mw: Vec<f64> = grad_to_vec(&grad_try)
                    .iter()
                    .zip(&inv_sqrt_m)
                    .map(|(g, im)| g * im)
                    .collect();
                e_best = e_try;
                g_best_mw = g_mw.clone();

                // Radial unit vector r = (q_sphere - q_pivot) / half_s
                let mut r_vec: Vec<f64> = q_sphere
                    .iter()
                    .zip(&q_pivot)
                    .map(|(q, qp)| q - qp)
                    .collect();
                let rn = vec_norm(&r_vec).max(1.0e-12);
                for v in &mut r_vec {
                    *v /= rn;
                }
                let g_dot_r: f64 = g_mw.iter().zip(&r_vec).map(|(a, b)| a * b).sum();
                let g_perp: Vec<f64> = g_mw
                    .iter()
                    .zip(&r_vec)
                    .map(|(g, r)| g - g_dot_r * r)
                    .collect();
                if vec_norm(&g_perp) < 2.0e-4 {
                    break;
                }
                let gp_norm = vec_norm(&g_perp);
                let step_len = (0.3 * half_s).min(gp_norm * 0.5);
                let mut q_next: Vec<f64> = q_sphere
                    .iter()
                    .zip(&g_perp)
                    .map(|(q, gp)| q - (step_len / gp_norm) * gp)
                    .collect();
                // Re-project cleanly onto hypersphere ||q_next - q_pivot|| = half_s
                let mut d_piv: Vec<f64> = q_next.iter().zip(&q_pivot).map(|(a, b)| a - b).collect();
                let dn = vec_norm(&d_piv).max(1.0e-12);
                for i in 0..n_dim {
                    d_piv[i] *= half_s / dn;
                    q_next[i] = q_pivot[i] + d_piv[i];
                }
                q_sphere = q_next;
            }

            let x_fin: Vec<f64> = q_sphere
                .iter()
                .zip(&inv_sqrt_m)
                .map(|(q, im)| q * im)
                .collect();
            let mol_fin = molecule_with_coords(ts_molecule, &x_fin)?;
            let (e_fin, g_fin) = eval_fn(&mol_fin)?;
            let _ = e_best;
            let (max_f, rms_f) = norms(&grad_to_vec(&g_fin));

            branch.push(IrcPoint {
                step_index: (step_k as isize) * (sign as isize),
                reaction_coord_amu_sqrt_bohr: sign * (step_k as f64) * step_size_amu_sqrt_bohr,
                energy_ha: e_fin,
                max_force: max_f,
                rms_force: rms_f,
                coords_bohr: atom_coords_slice(&mol_fin),
            });

            if rms_f < 5.0e-4 || (step_k > 1 && e_fin > cur_e + 1.0e-5) {
                conv_min = true;
                break;
            }
            cur_e = e_fin;
            q_cur = q_sphere;

            // Next tangent direction = -g_mw / ||g_mw||
            let g_cur_mw: Vec<f64> = grad_to_vec(&g_fin)
                .iter()
                .zip(&inv_sqrt_m)
                .map(|(g, im)| g * im)
                .collect();
            let _ = g_best_mw;
            let gn = vec_norm(&g_cur_mw).max(1.0e-12);
            init_dir = g_cur_mw.iter().map(|g| -g / gn).collect();
        }
        Ok((branch, conv_min))
    };

    let (fwd, fwd_conv) = if matches!(direction, IrcDirection::Both | IrcDirection::Forward) {
        follow_branch(1.0, &mut eval_energy_grad)?
    } else {
        (Vec::new(), true)
    };
    let (mut rev, rev_conv) = if matches!(direction, IrcDirection::Both | IrcDirection::Reverse) {
        follow_branch(-1.0, &mut eval_energy_grad)?
    } else {
        (Vec::new(), true)
    };
    rev.reverse();

    let mut points = Vec::with_capacity(rev.len() + 1 + fwd.len());
    points.extend(rev);
    points.push(IrcPoint {
        step_index: 0,
        reaction_coord_amu_sqrt_bohr: 0.0,
        energy_ha: ts_energy,
        max_force: ts_max_f,
        rms_force: ts_rms_f,
        coords_bohr: atom_coords_slice(ts_molecule),
    });
    points.extend(fwd);

    Ok(IrcResult {
        ts_energy_ha: ts_energy,
        step_size_amu_sqrt_bohr,
        points,
        forward_converged: fwd_conv,
        reverse_converged: rev_conv,
    })
}

fn constrained_projector(
    mol: &Molecule,
    primitives: &[InternalPrimitive],
    frozen_indices: &[usize],
) -> Result<Matrix64> {
    let base_proj = vibrational_projector(mol)?;
    if frozen_indices.is_empty() {
        return Ok(base_proj);
    }
    let n3 = mol.atoms.len() * 3;
    let (_, b_mat) = evaluate_internals_and_b(mol, primitives);

    // Orthonormalize B[frozen_indices] inside vibrational subspace via Gram-Schmidt
    let mut con_basis: Vec<Vec<f64>> = Vec::with_capacity(frozen_indices.len());
    for &f_idx in frozen_indices {
        let row: Vec<f64> = (0..n3).map(|c| b_mat.get(f_idx, c)).collect();
        let mut v = matvec(&base_proj, &row, n3);
        for q in &con_basis {
            let dot: f64 = v.iter().zip(q).map(|(a, b)| a * b).sum();
            for i in 0..n3 {
                v[i] -= dot * q[i];
            }
        }
        let vn = vec_norm(&v);
        if vn > 1.0e-7 {
            for val in &mut v {
                *val /= vn;
            }
            con_basis.push(v);
        }
    }

    let mut proj = base_proj;
    for q in &con_basis {
        for r in 0..n3 {
            for c in 0..n3 {
                proj.add_assign_at(r, c, -q[r] * q[c]);
            }
        }
    }
    Ok(proj)
}

fn enforce_frozen_internals(
    mol: &Molecule,
    primitives: &[InternalPrimitive],
    targets: &[(usize, f64)],
) -> Result<Molecule> {
    if targets.is_empty() {
        return Ok(mol.clone());
    }
    let mut cur = mol.clone();
    for _ in 0..8 {
        let (q_now, b_now) = evaluate_internals_and_b(&cur, primitives);
        let m_con = targets.len();
        let n3 = cur.atoms.len() * 3;
        let mut b_con = Matrix64::zeros(m_con, n3);
        let mut diff = vec![0.0; m_con];
        let mut max_err = 0.0_f64;
        for (row, &(idx, tgt)) in targets.iter().enumerate() {
            let mut d = tgt - q_now[idx];
            if primitives[idx].is_dihedral() {
                while d > std::f64::consts::PI {
                    d -= 2.0 * std::f64::consts::PI;
                }
                while d <= -std::f64::consts::PI {
                    d += 2.0 * std::f64::consts::PI;
                }
            }
            max_err = max_err.max(d.abs());
            diff[row] = d;
            for c in 0..n3 {
                b_con.set(row, c, b_now.get(idx, c));
            }
        }
        if max_err < 1.0e-10 {
            return Ok(cur);
        }
        let (_, b_pinv) = wilson_generalized_inverse(&b_con)?;
        let mut dx = vec![0.0; n3];
        for (r, dx_r) in dx.iter_mut().enumerate().take(n3) {
            let mut acc = 0.0;
            for (c, &dc) in diff.iter().enumerate().take(m_con) {
                acc += b_pinv.get(r, c) * dc;
            }
            *dx_r = acc;
        }
        let cur_x = coords_vec(&cur);
        let nx: Vec<f64> = cur_x.iter().zip(&dx).map(|(a, b)| a + b).collect();
        cur = molecule_with_coords(&cur, &nx)?;
    }
    Ok(cur)
}

fn compute_fd_hessian_from_grad<F>(
    mol: &Molecule,
    step: f64,
    eval_energy_grad: &mut F,
) -> Result<Vec<f64>>
where
    F: FnMut(&Molecule) -> Result<(f64, NuclearGradient)>,
{
    let n_dim = mol.atoms.len() * 3;
    let x0 = coords_vec(mol);
    let mut hess = vec![0.0; n_dim * n_dim];
    for col in 0..n_dim {
        let mut xp = x0.clone();
        let mut xm = x0.clone();
        xp[col] += step;
        xm[col] -= step;
        let mp = molecule_with_coords(mol, &xp)?;
        let mm = molecule_with_coords(mol, &xm)?;
        let (_, gp) = eval_energy_grad(&mp)?;
        let (_, gm) = eval_energy_grad(&mm)?;
        let gpv = grad_to_vec(&gp);
        let gmv = grad_to_vec(&gm);
        for row in 0..n_dim {
            hess[row * n_dim + col] = (gpv[row] - gmv[row]) / (2.0 * step);
        }
    }
    // Symmetrize
    for r in 0..n_dim {
        for c in 0..r {
            let avg = 0.5 * (hess[r * n_dim + c] + hess[c * n_dim + r]);
            hess[r * n_dim + c] = avg;
            hess[c * n_dim + r] = avg;
        }
    }
    Ok(hess)
}

fn count_negative_vibrational_modes(hess: &[f64], proj: &Matrix64) -> Result<(usize, f64)> {
    let n = proj.nrows();
    let h_mat = Matrix64::from_row_major(n, n, hess)?;
    let hp = proj.matmul(&h_mat)?.matmul(proj)?;
    let eig = hp.symmetric_eigh()?;
    let mut n_neg = 0usize;
    let mut min_vib = f64::INFINITY;
    for (k, &ev) in eig.eigenvalues.iter().enumerate() {
        // Skip translational/rotational null modes (norm in proj subspace ~ 0)
        let v: Vec<f64> = (0..n).map(|r| eig.eigenvectors.get(r, k)).collect();
        let pv = matvec(proj, &v, n);
        if vec_norm(&pv) < 0.5 {
            continue;
        }
        min_vib = min_vib.min(ev);
        if ev < -1.0e-5 {
            n_neg += 1;
        }
    }
    Ok((n_neg, if min_vib.is_finite() { min_vib } else { 0.0 }))
}

fn compute_prfo_step(
    hess: &[f64],
    proj: &Matrix64,
    g_vec: &[f64],
    trust_radius: f64,
    mode_track: Option<&[f64]>,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let n = g_vec.len();
    let h_mat = Matrix64::from_row_major(n, n, hess)?;
    let hp = proj.matmul(&h_mat)?.matmul(proj)?;
    let eig = hp.symmetric_eigh()?;

    let mut vib_modes: Vec<(usize, f64, f64)> = Vec::new();
    for (k, &ev) in eig.eigenvalues.iter().enumerate() {
        let v: Vec<f64> = (0..n).map(|r| eig.eigenvectors.get(r, k)).collect();
        let pv = matvec(proj, &v, n);
        if vec_norm(&pv) < 0.5 {
            continue;
        }
        let gk: f64 = (0..n).map(|i| eig.eigenvectors.get(i, k) * g_vec[i]).sum();
        vib_modes.push((k, ev, gk));
    }
    if vib_modes.is_empty() {
        return Ok((vec![0.0; n], vec![0.0; n]));
    }

    // Select uphill (TS) mode: max overlap with previous TS vector, or lowest eigenvalue
    let ts_pos = if let Some(prev) = mode_track {
        vib_modes
            .iter()
            .enumerate()
            .max_by(|a, b| {
                let oa: f64 = (0..n)
                    .map(|i| eig.eigenvectors.get(i, a.1.0) * prev[i])
                    .sum::<f64>()
                    .abs();
                let ob: f64 = (0..n)
                    .map(|i| eig.eigenvectors.get(i, b.1.0) * prev[i])
                    .sum::<f64>()
                    .abs();
                oa.partial_cmp(&ob).unwrap_or(std::cmp::Ordering::Equal)
            })
            .map(|(i, _)| i)
            .unwrap_or(0)
    } else {
        0
    };

    let (ts_k, ts_ev, ts_g) = vib_modes[ts_pos];
    // Upward P-RFO shift lambda_P = 0.5 * (ts_ev + sqrt(ts_ev^2 + 4 * ts_g^2))
    let lam_p = 0.5 * (ts_ev + (ts_ev * ts_ev + 4.0 * ts_g * ts_g).sqrt());
    let mut denom_p = ts_ev - lam_p;
    if denom_p.abs() < 1.0e-8 {
        denom_p = if ts_ev >= 0.0 { 0.05 } else { -0.05 };
    }
    let step_ts = -ts_g / denom_p;

    // Downward shift lambda_N < min remaining eigenvalues
    let min_min_ev = vib_modes
        .iter()
        .enumerate()
        .filter(|&(idx, _)| idx != ts_pos)
        .map(|(_, m)| m.1)
        .fold(f64::INFINITY, f64::min);
    let lam_n_limit = if min_min_ev.is_finite() {
        min_min_ev.min(0.0) - 1.0e-4
    } else {
        -1.0e-4
    };
    let mut lam_n = lam_n_limit;
    for _ in 0..20 {
        let mut rhs = 0.0;
        for (idx, &(_, ev, gk)) in vib_modes.iter().enumerate() {
            if idx == ts_pos {
                continue;
            }
            rhs -= (gk * gk) / (ev - lam_n);
        }
        if !rhs.is_finite() {
            break;
        }
        lam_n = rhs.min(lam_n_limit);
    }

    let mut dx = vec![0.0; n];
    for (i, dx_i) in dx.iter_mut().enumerate().take(n) {
        *dx_i += step_ts * eig.eigenvectors.get(i, ts_k);
    }
    for (idx, &(k, ev, gk)) in vib_modes.iter().enumerate() {
        if idx == ts_pos {
            continue;
        }
        let coeff = -gk / (ev - lam_n);
        for (i, dx_i) in dx.iter_mut().enumerate().take(n) {
            *dx_i += coeff * eig.eigenvectors.get(i, k);
        }
    }

    let dnorm = vec_norm(&dx);
    if dnorm > trust_radius {
        let scale = trust_radius / dnorm;
        for v in &mut dx {
            *v *= scale;
        }
    }

    let chosen_mode: Vec<f64> = (0..n).map(|i| eig.eigenvectors.get(i, ts_k)).collect();
    Ok((dx, chosen_mode))
}

/// Bofill (1994) SR1/PSB Hessian update for Transition State optimization.
fn bofill_hessian_update(hess: &mut [f64], s: &[f64], y: &[f64]) {
    let n = s.len();
    let sn2: f64 = s.iter().map(|v| v * v).sum();
    if sn2 < 1.0e-18 {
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
    let j_vec: Vec<f64> = y.iter().zip(&hs).map(|(yi, hsi)| yi - hsi).collect();
    let j_norm2: f64 = j_vec.iter().map(|v| v * v).sum();
    let js: f64 = j_vec.iter().zip(s).map(|(a, b)| a * b).sum();
    if j_norm2 < 1.0e-18 {
        return;
    }

    let phi = (1.0 - (js * js) / (j_norm2 * sn2)).clamp(0.0, 1.0);
    for i in 0..n {
        for j in 0..n {
            let psb = (j_vec[i] * s[j] + s[i] * j_vec[j]) / sn2 - js * s[i] * s[j] / (sn2 * sn2);
            let sr1 = if js.abs() > 1.0e-10 {
                j_vec[i] * j_vec[j] / js
            } else {
                psb
            };
            hess[i * n + j] += (1.0 - phi) * sr1 + phi * psb;
        }
    }
}

fn damped_bfgs(hess: &mut [f64], s: &[f64], y: &[f64]) {
    let n = s.len();
    if vec_norm(s) < 1.0e-12 {
        return;
    }
    let mut hs = vec![0.0; n];
    for i in 0..n {
        for j in 0..n {
            hs[i] += hess[i * n + j] * s[j];
        }
    }
    let shs: f64 = s.iter().zip(&hs).map(|(a, b)| a * b).sum();
    if shs <= 1.0e-14 {
        return;
    }
    let sy: f64 = s.iter().zip(y).map(|(a, b)| a * b).sum();
    let theta = if sy >= 0.2 * shs {
        1.0
    } else {
        (0.8 * shs) / (shs - sy)
    };
    let r: Vec<f64> = (0..n)
        .map(|i| theta * y[i] + (1.0 - theta) * hs[i])
        .collect();
    let sr: f64 = s.iter().zip(&r).map(|(a, b)| a * b).sum();
    if sr <= 1.0e-14 {
        return;
    }
    for i in 0..n {
        for j in 0..n {
            hess[i * n + j] += r[i] * r[j] / sr - hs[i] * hs[j] / shs;
        }
    }
}

fn coords_vec(mol: &Molecule) -> Vec<f64> {
    mol.atoms.iter().flat_map(|a| a.position_bohr.0).collect()
}

fn atom_coords_slice(mol: &Molecule) -> Vec<[f64; 3]> {
    mol.atoms.iter().map(|a| a.position_bohr.0).collect()
}

fn molecule_with_coords(template: &Molecule, x: &[f64]) -> Result<Molecule> {
    let atoms = template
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
    grad.gradient_ha_per_bohr.iter().flat_map(|g| *g).collect()
}

fn project_gradient(mol: &Molecule, grad: &NuclearGradient) -> Vec<f64> {
    let raw = grad_to_vec(grad);
    let proj = match vibrational_projector(mol) {
        Ok(p) => p,
        Err(_) => return raw,
    };
    matvec(&proj, &raw, raw.len())
}

fn matvec(m: &Matrix64, v: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n];
    for (r, out_r) in out.iter_mut().enumerate().take(n) {
        let mut acc = 0.0;
        for (c, &vc) in v.iter().enumerate().take(n) {
            acc += m.get(r, c) * vc;
        }
        *out_r = acc;
    }
    out
}

fn norms(v: &[f64]) -> (f64, f64) {
    let max_val = v.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
    let rms = (v.iter().map(|&x| x * x).sum::<f64>() / v.len().max(1) as f64).sqrt();
    (max_val, rms)
}

fn vec_norm(v: &[f64]) -> f64 {
    v.iter().map(|&x| x * x).sum::<f64>().sqrt()
}
