//! Kohn-Sham DFT quadrature assembly and RKS / UKS self-consistent solvers.

use std::sync::atomic::{AtomicBool, Ordering};

use basis_sets::{BasisSet, ContractedShell, cartesian_normalization, cartesian_tuples};
use compute_backend::ComputeBackend;
use linear_algebra::{
    DEFAULT_OVERLAP_THRESHOLD, Matrix64, matmul_at_b_slice_seq, matmul_slice_seq,
};
use molecular_integrals::{
    DfIntegrals, SchwarzMatrix, build_k_lr_direct, cartesian_to_spherical_matrix,
    compute_one_electron_integrals,
};
use molecule_model::Molecule;
use quantum_types::constants::AU_TO_DEBYE;
use quantum_types::{EngineError, ExternalPotential, Result, SpinKind};
use rayon::prelude::*;
use scf_core::diis::DiisExtrapolator;
use scf_core::sad::build_sad_density;
use scf_core::{InitialGuess, ScfCycleRecord};
use serde::{Deserialize, Serialize};

use crate::grid::{GridLevel, GridPoint, MolecularGrid};
use crate::xc::{XcFunctional, XcFunctionalSpec, XcPointOutput, evaluate_xc_point_meta};

/// Cloneable, `Debug`-printable handle to a runtime-loaded [`XcFunctionalSpec`] (e.g. `libxc`).
#[derive(Clone)]
pub struct CustomXc(pub std::sync::Arc<dyn XcFunctionalSpec>);

impl std::fmt::Debug for CustomXc {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "CustomXc({})", self.0.name())
    }
}

/// Configuration for Kohn-Sham DFT (`RKS` or `UKS`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DftConfig {
    pub functional: XcFunctional,
    /// Optional runtime-loaded XC functional (e.g. `libxc`). When `Some`, overrides `functional`.
    #[serde(skip)]
    pub custom_xc: Option<CustomXc>,
    pub grid: GridLevel,
    pub max_cycles: usize,
    pub energy_tol: f64,
    pub density_rms_tol: f64,
    /// Require `RMS(dP) < density_rms_tol` for convergence.
    #[serde(default = "default_true_dft")]
    pub require_density_rms: bool,
    /// Optional maximum commutator error `max|[F,D]|` threshold.
    #[serde(default)]
    pub commutator_tol: Option<f64>,
    pub eri_threshold: f64,
    pub overlap_threshold: f64,
    pub diis_subspace: usize,
    pub guess: InitialGuess,
    /// Optional memory budget in bytes for the in-core ERI cache (`None` forces direct J/K).
    #[serde(default)]
    pub eri_cache_budget_bytes: Option<u64>,
    /// Optional occupied orbitals from a previous geometry for overlap-projected initial guess.
    #[serde(skip)]
    pub reuse_guess: Option<scf_core::OrbitalReuseGuess>,
    /// Optional memory budget in bytes for the AO-on-grid cache (`None` caches all batches).
    #[serde(default)]
    pub ao_cache_budget_bytes: Option<u64>,
    /// AO basis-function screening threshold per spatial batch (`None` uses default `1e-12`; `Some(0.0)` disables screening).
    #[serde(default)]
    pub ao_screen_threshold: Option<f64>,
    /// Start early SCF cycles on a coarser grid (`(50,194)` for `(99,590)`), then switch to the full grid
    /// before convergence so the final energy, density, and gradient come strictly from the full grid.
    #[serde(default)]
    pub grid_ramp: bool,
}

/// Returns `false` when `OPENQC_GRID_RAMP=0`, otherwise `true`.
#[inline]
pub fn grid_ramp_enabled() -> bool {
    std::env::var("OPENQC_GRID_RAMP").ok().as_deref() != Some("0")
}

/// Coarse grid used for early SCF cycles when ramping is active.
#[inline]
const fn coarse_ramp_grid(full: GridLevel) -> Option<GridLevel> {
    match full {
        GridLevel::UltraFine | GridLevel::SuperFine => Some(GridLevel::Medium),
        GridLevel::Coarse | GridLevel::Medium | GridLevel::Fine => None,
    }
}

fn default_true_dft() -> bool {
    true
}

impl DftConfig {
    #[must_use]
    pub fn xc_name(&self) -> &str {
        match &self.custom_xc {
            Some(c) => c.0.name(),
            None => self.functional.name(),
        }
    }

    #[must_use]
    pub fn xc_hf_fraction(&self) -> f64 {
        match &self.custom_xc {
            Some(c) => c.0.hf_exchange_fraction(),
            None => self.functional.hf_exchange_fraction(),
        }
    }

    #[must_use]
    pub fn xc_rsh_params(&self) -> Option<(f64, f64, f64)> {
        match &self.custom_xc {
            Some(c) => c.0.rsh_params(),
            None => self.functional.rsh_params(),
        }
    }

    #[must_use]
    pub fn xc_is_gga(&self) -> bool {
        match &self.custom_xc {
            Some(c) => c.0.is_gga(),
            None => self.functional.is_gga(),
        }
    }

    #[must_use]
    pub fn xc_is_meta_gga(&self) -> bool {
        match &self.custom_xc {
            Some(c) => c.0.is_meta_gga(),
            None => self.functional.is_meta_gga(),
        }
    }
}

impl Default for DftConfig {
    fn default() -> Self {
        Self {
            functional: XcFunctional::B3lyp,
            custom_xc: None,
            grid: GridLevel::UltraFine,
            max_cycles: 128,
            energy_tol: 1.0e-8,
            density_rms_tol: 1.0e-8,
            require_density_rms: true,
            commutator_tol: None,
            eri_threshold: 1.0e-12,
            overlap_threshold: DEFAULT_OVERLAP_THRESHOLD,
            diis_subspace: 8,
            guess: InitialGuess::Sad,
            eri_cache_budget_bytes: None,
            reuse_guess: None,
            ao_cache_budget_bytes: None,
            ao_screen_threshold: None,
            grid_ramp: false,
        }
    }
}

/// Converged Kohn-Sham DFT result (supports both restricted and unrestricted spin).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DftResult {
    pub functional: XcFunctional,
    pub spin_kind: SpinKind,
    pub n_electrons: usize,
    pub n_alpha: usize,
    pub n_beta: usize,
    pub n_basis: usize,
    pub n_independent: usize,
    pub grid_points: usize,
    pub grid_integrated_electrons: f64,
    pub nuclear_repulsion_ha: f64,
    pub xc_energy_ha: f64,
    pub total_energy_ha: f64,
    pub converged: bool,
    pub cycles: Vec<ScfCycleRecord>,
    pub alpha_orbital_energies_ha: Vec<f64>,
    pub beta_orbital_energies_ha: Option<Vec<f64>>,
    pub alpha_mo_coefficients: Vec<f64>,
    pub beta_mo_coefficients: Option<Vec<f64>>,
    pub alpha_density_matrix: Vec<f64>,
    pub beta_density_matrix: Option<Vec<f64>>,
    pub mulliken_charges: Vec<f64>,
    pub dipole_au: [f64; 3],
    pub dipole_debye: f64,
    #[serde(default)]
    pub ao_cache_note: String,
}

/// Execute Restricted Kohn-Sham (RKS) DFT.
pub fn run_rks<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<DftResult>
where
    F: FnMut(&ScfCycleRecord),
{
    run_rks_with_ext(molecule, basis, backend, config, None, cancel, on_cycle)
}

/// Reusable DFT SCF artifacts that can be passed directly to `dft_gradient_with_artifacts`
/// so the molecular grid and Schwarz screening matrix are built only once per geometry.
pub struct DftScfArtifacts {
    pub grid: MolecularGrid,
    pub schwarz: SchwarzMatrix,
}

/// Execute RKS DFT with an optional external density-dependent potential (e.g., PCM).
pub fn run_rks_with_ext<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<DftResult>
where
    F: FnMut(&ScfCycleRecord),
{
    let (res, _) =
        run_rks_with_artifacts(molecule, basis, backend, config, ext_pot, cancel, on_cycle)?;
    Ok(res)
}

/// Execute RKS DFT and return both the converged result and reusable grid/Schwarz artifacts.
pub fn run_rks_with_artifacts<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<(DftResult, DftScfArtifacts)>
where
    F: FnMut(&ScfCycleRecord),
{
    run_rks_with_artifacts_and_df(
        molecule, basis, backend, config, ext_pot, None, cancel, on_cycle,
    )
}

/// Execute closed-shell RKS SCF with optional external potential and optional DF/RI integrals.
/// For pure functionals (`c_hf == 0`), uses `RI-J`; for global hybrids, uses `RI-JK` (with `c_occ`
/// from the previous cycle). Range-separated hybrids with DF return `UnsupportedFeature`.
#[allow(clippy::too_many_arguments)]
pub fn run_rks_with_artifacts_and_df<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    df: Option<&DfIntegrals>,
    cancel: Option<&AtomicBool>,
    mut on_cycle: F,
) -> Result<(DftResult, DftScfArtifacts)>
where
    F: FnMut(&ScfCycleRecord),
{
    molecule.validate()?;
    let (n_alpha, n_beta) = molecule.spin_electron_counts()?;
    if n_alpha != n_beta {
        return Err(EngineError::UnsupportedFeature(
            "RKS requires closed-shell singlet; use UKS for open-shell systems".into(),
        ));
    }
    let n_occ = n_alpha;
    let n_basis = basis.n_basis();
    let one_e = compute_one_electron_integrals(molecule, basis)?;
    let ortho = {
        let _s =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::SetupAndBasis);
        one_e
            .overlap
            .build_orthogonalizer(config.overlap_threshold)?
    };
    let n_indep = ortho.n_independent;
    let schwarz = SchwarzMatrix::compute(basis)?;
    let sph_mats = precompute_sph_mats(basis);
    let ramp_coarse = if config.grid_ramp && grid_ramp_enabled() {
        coarse_ramp_grid(config.grid)
    } else {
        None
    };
    let mut on_coarse = ramp_coarse.is_some();
    let initial_grid_level = ramp_coarse.unwrap_or(config.grid);
    let mut grid = {
        let _g =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::DftGridBuild);
        MolecularGrid::build(molecule, initial_grid_level)
    };
    let mut pre_grid = {
        let _ao = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::AoValuesOnGrid,
        );
        PrecomputedGridAo::build(
            basis,
            &sph_mats,
            &grid.points,
            config.xc_is_gga(),
            config.ao_screen_threshold.unwrap_or(1.0e-12),
            config.ao_cache_budget_bytes,
        )?
    };
    quantum_types::stage_timers::inc_grid(grid.points.len() as u64, pre_grid.batches.len() as u64);
    let mut full_cycles: usize = 0;
    let e_nn = molecule.nuclear_repulsion_energy();

    let mut density = Matrix64::zeros(n_basis, n_basis);
    let mut eps = vec![0.0; n_indep];
    let mut mo = Matrix64::zeros(n_basis, n_indep);
    let mut cycles = Vec::with_capacity(32);
    let mut converged = false;
    let mut prev_energy = 0.0;
    let mut final_xc_energy = 0.0;
    let mut final_ne_grid = 0.0;

    let c_hf = config.xc_hf_fraction();
    let rsh = config.xc_rsh_params();
    if df.is_some() && rsh.is_some() {
        return Err(EngineError::UnsupportedFeature(format!(
            "density fitting is not yet supported for range-separated hybrid {}",
            config.xc_name()
        )));
    }
    let eri_cache_mode = if df.is_some() {
        molecular_integrals::EriCacheMode::Disabled {
            needed_bytes: 0,
            budget_bytes: 0,
        }
    } else {
        molecular_integrals::try_build_eri_cache_mode(
            basis,
            &schwarz,
            config.eri_threshold,
            None,
            config.eri_cache_budget_bytes,
        )?
    };
    let rsh_eri_cache = match (rsh, config.eri_cache_budget_bytes) {
        (Some((omega, cx_sr, cx_lr)), Some(total_budget)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
            let used = match eri_cache_mode {
                molecular_integrals::EriCacheMode::Full(ref c) => c.bytes_used,
                molecular_integrals::EriCacheMode::SemiDirect(ref sd) => sd.cached.bytes_used,
                molecular_integrals::EriCacheMode::Disabled { .. } => 0,
            };
            let rem = total_budget.saturating_sub(used);
            molecular_integrals::try_build_eri_cache(
                basis,
                &schwarz,
                config.eri_threshold,
                Some(omega),
                Some(rem),
            )?
        }
        _ => None,
    };

    let try_reuse = config.reuse_guess.is_some() && scf_core::guess_reuse_enabled();
    let attempts: &[bool] = if try_reuse { &[true, false] } else { &[false] };

    for &use_reuse in attempts {
        let projected = if use_reuse {
            if let Some(ref reuse) = config.reuse_guess {
                if let Some(c_prime) = scf_core::project_occupied_orbitals(
                    &reuse.c_occ_alpha,
                    &one_e.overlap,
                    backend,
                )? {
                    let cc = backend.matmul(&c_prime, &c_prime.transpose())?;
                    Some(scale_mat(&cc, 2.0))
                } else {
                    None
                }
            } else {
                None
            }
        } else {
            None
        };
        if use_reuse && projected.is_none() {
            continue;
        }
        let used_projected = projected.is_some();
        density = match projected {
            Some(p) => p,
            None => build_sad_density(molecule, basis, backend)?,
        };
        eps.fill(0.0);
        mo = Matrix64::zeros(n_basis, n_indep);
        let mut diis = DiisExtrapolator::new(config.diis_subspace);
        prev_energy = 0.0;
        cycles.clear();
        converged = false;
        final_xc_energy = 0.0;
        final_ne_grid = 0.0;
        let mut diverged = false;
        let max_attempt_cycles = if use_reuse && config.max_cycles > 32 {
            32
        } else {
            config.max_cycles
        };

        let use_inc_direct = !matches!(eri_cache_mode, molecular_integrals::EriCacheMode::Full(_))
            && df.is_none()
            && std::env::var("OPENQC_DIRECT_NON_INCREMENTAL")
                .ok()
                .as_deref()
                != Some("1");
        let mut prev_direct: Option<(Matrix64, Matrix64, Matrix64)> = None;
        let mut force_verify_full = false;
        let mut prev_rsh_lr: Option<(Matrix64, Matrix64)> = None;
        let mut stopped_by_request = false;
        let stop_limit = quantum_types::heartbeat::stop_after_cycles_limit();

        for cycle in 1..=max_attempt_cycles {
            if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
                quantum_types::heartbeat::clear_active_scf_cycle();
                return Err(EngineError::Numerical(
                    "calculation cancelled by caller".into(),
                ));
            }
            quantum_types::heartbeat::set_active_scf_cycle(cycle);
            quantum_types::stage_timers::inc_scf_cycles(1);

            let need_k = c_hf.abs() > 1.0e-15 || rsh.is_some_and(|(_, sr, _)| sr.abs() > 1.0e-15);
            let mut used_full_jk = true;
            let (j_mat, k_mat) = if let Some(df_int) = df {
                let _eri = quantum_types::stage_timers::parallel_scope(
                    quantum_types::stage_timers::Stage::EriJkBuild,
                );
                let j_df = df_int.compute_j(&density);
                if !need_k {
                    (j_df, Matrix64::zeros(n_basis, n_basis))
                } else if cycle > 1 || used_projected {
                    let mut c_occ = Matrix64::zeros(n_basis, n_occ);
                    for r in 0..n_basis {
                        for c in 0..n_occ {
                            c_occ.set(r, c, mo.get(r, c));
                        }
                    }
                    let ka = df_int.compute_k_from_occ(&c_occ);
                    let mut k_tot = Matrix64::zeros(n_basis, n_basis);
                    for r in 0..n_basis {
                        for c in 0..n_basis {
                            k_tot.set(r, c, 2.0 * ka.get(r, c));
                        }
                    }
                    (j_df, k_tot)
                } else {
                    let (_, k_ex) = molecular_integrals::build_jk_direct_screened(
                        basis,
                        &schwarz,
                        &density,
                        config.eri_threshold,
                        None,
                        false,
                        true,
                    )?;
                    (j_df, k_ex)
                }
            } else if let molecular_integrals::EriCacheMode::Full(ref cache) = eri_cache_mode {
                if need_k {
                    cache.contract_jk(basis, &density)?
                } else {
                    (
                        cache.contract_j(basis, &density)?,
                        Matrix64::zeros(n_basis, n_basis),
                    )
                }
            } else if let molecular_integrals::EriCacheMode::SemiDirect(ref sd) = eri_cache_mode {
                if use_inc_direct
                    && let Some((ref prev_p, ref prev_j, ref prev_k)) = prev_direct
                    && !force_verify_full
                    && !(cycle - 1).is_multiple_of(8)
                {
                    used_full_jk = false;
                    let dp = sub_mats(&density, prev_p);
                    let (dj, dk) = sd.contract_jk(
                        basis,
                        &schwarz,
                        &dp,
                        config.eri_threshold,
                        None,
                        true,
                        need_k,
                    )?;
                    let mut j_cur = prev_j.clone();
                    let mut k_cur = prev_k.clone();
                    for r in 0..n_basis {
                        for c in 0..n_basis {
                            j_cur.set(r, c, j_cur.get(r, c) + dj.get(r, c));
                            if need_k {
                                k_cur.set(r, c, k_cur.get(r, c) + dk.get(r, c));
                            }
                        }
                    }
                    prev_direct = Some((density.clone(), j_cur.clone(), k_cur.clone()));
                    (j_cur, k_cur)
                } else {
                    force_verify_full = false;
                    let (j_full, k_full) = sd.contract_jk(
                        basis,
                        &schwarz,
                        &density,
                        config.eri_threshold,
                        None,
                        true,
                        need_k,
                    )?;
                    if use_inc_direct {
                        prev_direct = Some((density.clone(), j_full.clone(), k_full.clone()));
                    }
                    (j_full, k_full)
                }
            } else if use_inc_direct
                && let Some((ref prev_p, ref prev_j, ref prev_k)) = prev_direct
                && !force_verify_full
                && !(cycle - 1).is_multiple_of(8)
            {
                used_full_jk = false;
                let dp = sub_mats(&density, prev_p);
                let (dj, dk) = molecular_integrals::build_jk_direct_screened(
                    basis,
                    &schwarz,
                    &dp,
                    config.eri_threshold,
                    None,
                    true,
                    need_k,
                )?;
                let mut j_cur = prev_j.clone();
                let mut k_cur = prev_k.clone();
                for r in 0..n_basis {
                    for c in 0..n_basis {
                        j_cur.set(r, c, j_cur.get(r, c) + dj.get(r, c));
                        if need_k {
                            k_cur.set(r, c, k_cur.get(r, c) + dk.get(r, c));
                        }
                    }
                }
                prev_direct = Some((density.clone(), j_cur.clone(), k_cur.clone()));
                (j_cur, k_cur)
            } else {
                force_verify_full = false;
                let (j_full, k_full) = molecular_integrals::build_jk_direct_screened(
                    basis,
                    &schwarz,
                    &density,
                    config.eri_threshold,
                    None,
                    true,
                    need_k,
                )?;
                if use_inc_direct {
                    prev_direct = Some((density.clone(), j_full.clone(), k_full.clone()));
                }
                (j_full, k_full)
            };
            let k_lr_mat = match rsh {
                Some((omega, cx_sr, cx_lr)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
                    let (_, k_lr) = if let Some(ref rsh_cache) = rsh_eri_cache {
                        rsh_cache.contract_jk(basis, &density)?
                    } else if !used_full_jk && let Some((ref prev_p, ref prev_klr)) = prev_rsh_lr {
                        let dp = sub_mats(&density, prev_p);
                        let dklr =
                            build_k_lr_direct(basis, &schwarz, &dp, config.eri_threshold, omega)?;
                        let mut cur = prev_klr.clone();
                        for r in 0..n_basis {
                            for c in 0..n_basis {
                                cur.set(r, c, cur.get(r, c) + dklr.get(r, c));
                            }
                        }
                        prev_rsh_lr = Some((density.clone(), cur.clone()));
                        (Matrix64::zeros(n_basis, n_basis), cur)
                    } else {
                        let k = build_k_lr_direct(
                            basis,
                            &schwarz,
                            &density,
                            config.eri_threshold,
                            omega,
                        )?;
                        if use_inc_direct {
                            prev_rsh_lr = Some((density.clone(), k.clone()));
                        }
                        (Matrix64::zeros(n_basis, n_basis), k)
                    };
                    Some((cx_lr - cx_sr, k_lr))
                }
                _ => None,
            };
            let (e_xc, ne_grid, v_xc) = evaluate_vxc_restricted_pre(
                &pre_grid,
                basis,
                &sph_mats,
                &density,
                config.functional,
                config.custom_xc.as_ref().map(|c| c.0.as_ref()),
                backend,
            )?;

            let (f_orth, total_energy, elec_energy, delta_e, max_diis_err) = {
                let _la = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::DiisAndLinearAlgebra,
                );
                let mut fock = Matrix64::zeros(n_basis, n_basis);
                let mut h_plus_jk = Matrix64::zeros(n_basis, n_basis);
                for r in 0..n_basis {
                    for c in 0..n_basis {
                        let k_lr_term = k_lr_mat
                            .as_ref()
                            .map_or(0.0, |(c_lr, m)| c_lr * m.get(r, c));
                        let k_eff = 0.5 * (c_hf * k_mat.get(r, c) + k_lr_term);
                        let h_jk =
                            one_e.core_hamiltonian.get(r, c) + 0.5 * (j_mat.get(r, c) - k_eff);
                        h_plus_jk.set(r, c, h_jk);
                        fock.set(
                            r,
                            c,
                            one_e.core_hamiltonian.get(r, c) + j_mat.get(r, c) - k_eff
                                + v_xc.get(r, c),
                        );
                    }
                }

                let mut elec_energy = density.frobenius_dot(&h_plus_jk)? + e_xc;
                if let Some(ext) = ext_pot {
                    let (e_ext, v_ext) = ext.evaluate(&to_row_major(&density), n_basis)?;
                    elec_energy += e_ext;
                    let v_mat = Matrix64::from_row_major(n_basis, n_basis, &v_ext)?;
                    for r in 0..n_basis {
                        for c in 0..n_basis {
                            fock.set(r, c, fock.get(r, c) + v_mat.get(r, c));
                        }
                    }
                }
                let total_energy = elec_energy + e_nn;
                let delta_e = if cycle == 1 {
                    elec_energy
                } else {
                    total_energy - prev_energy
                };

                let fps = backend.matmul(&fock, &density)?.matmul(&one_e.overlap)?;
                let err_ao = sub_mats(&fps, &fps.transpose());
                let err_orth = ortho.x.transpose().matmul(&err_ao)?.matmul(&ortho.x)?;
                let (maybe_f, max_diis_err) = diis.push_and_extrapolate(fock.clone(), err_orth);
                let f_step = maybe_f.unwrap_or(fock);

                let f_orth = backend
                    .matmul(&ortho.x.transpose(), &f_step)?
                    .matmul(&ortho.x)?;
                (f_orth, total_energy, elec_energy, delta_e, max_diis_err)
            };
            let eig = {
                let _diag = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::Diagonalization,
                );
                let hb_d = quantum_types::heartbeat::StageHeartbeat::start(
                    "Diagonalization",
                    None,
                    &format!("N={n_indep}"),
                );
                let res = backend.symmetric_eigh(&f_orth)?;
                hb_d.finish(&format!("N={n_indep}"));
                res
            };
            let (new_mo, new_density) = {
                let _dens = quantum_types::stage_timers::scope(
                    quantum_types::stage_timers::Stage::DensityBuild,
                );
                let new_mo = backend.matmul(&ortho.x, &eig.eigenvectors)?;
                let new_density = build_closed_density(&new_mo, n_occ, backend)?;
                (new_mo, new_density)
            };
            let rms_dp = rms_diff(&new_density, &density);

            let rec = ScfCycleRecord {
                cycle,
                electronic_energy_ha: elec_energy,
                total_energy_ha: total_energy,
                delta_energy_ha: delta_e,
                rms_density_change: rms_dp,
                max_diis_error: max_diis_err,
            };
            on_cycle(&rec);
            cycles.push(rec);

            eps = eig.eigenvalues;
            mo = new_mo;
            density = new_density;
            prev_energy = total_energy;
            final_xc_energy = e_xc;
            final_ne_grid = ne_grid;

            if stop_limit.is_some_and(|n| cycle >= n) {
                stopped_by_request = true;
                eprintln!("stopped after {cycle} cycles by request (E={total_energy:.12} Eh)");
                break;
            }

            if on_coarse {
                if cycle >= 2 && (delta_e.abs() < 1.0e-3 && rms_dp < 1.0e-3 || cycle >= 6) {
                    grid = {
                        let _g = quantum_types::stage_timers::scope(
                            quantum_types::stage_timers::Stage::DftGridBuild,
                        );
                        MolecularGrid::build(molecule, config.grid)
                    };
                    pre_grid = {
                        let _ao = quantum_types::stage_timers::parallel_scope(
                            quantum_types::stage_timers::Stage::AoValuesOnGrid,
                        );
                        PrecomputedGridAo::build(
                            basis,
                            &sph_mats,
                            &grid.points,
                            config.xc_is_gga(),
                            config.ao_screen_threshold.unwrap_or(1.0e-12),
                            config.ao_cache_budget_bytes,
                        )?
                    };
                    quantum_types::stage_timers::inc_grid(
                        grid.points.len() as u64,
                        pre_grid.batches.len() as u64,
                    );
                    on_coarse = false;
                    full_cycles = 0;
                    diis = DiisExtrapolator::new(config.diis_subspace);
                }
            } else {
                full_cycles += 1;
                let e_ok = delta_e.abs() < config.energy_tol;
                let d_ok = !config.require_density_rms || rms_dp < config.density_rms_tol;
                let c_ok = config.commutator_tol.is_none_or(|tol| max_diis_err < tol);
                if full_cycles >= 2 && cycle > 1 && e_ok && d_ok && c_ok {
                    if !used_full_jk {
                        // Verify convergence against a full non-incremental Fock build.
                        force_verify_full = true;
                    } else {
                        converged = true;
                        break;
                    }
                }
            }
            if use_reuse
                && (!total_energy.is_finite() || ((2..=4).contains(&cycle) && delta_e > 0.25))
            {
                diverged = true;
                break;
            }
        }

        if !stopped_by_request && use_reuse && (diverged || !converged) {
            continue;
        }
        break;
    }

    if !converged && quantum_types::heartbeat::stop_after_cycles_limit().is_none() {
        return Err(EngineError::Numerical(format!(
            "RKS DFT failed to converge within {} cycles",
            config.max_cycles
        )));
    }
    quantum_types::heartbeat::clear_active_scf_cycle();

    let ps = density.matmul(&one_e.overlap)?;
    let mut mulliken_charges: Vec<f64> = molecule.atoms.iter().map(|a| a.nuclear_charge).collect();
    for bf in &basis.functions {
        mulliken_charges[bf.atom_index] -= ps.get(bf.index, bf.index);
    }

    let nuc = molecule.nuclear_dipole_au();
    let dipole_au = [
        nuc[0] - density.frobenius_dot(&one_e.dipole_x)?,
        nuc[1] - density.frobenius_dot(&one_e.dipole_y)?,
        nuc[2] - density.frobenius_dot(&one_e.dipole_z)?,
    ];
    let dipole_debye =
        (dipole_au[0].powi(2) + dipole_au[1].powi(2) + dipole_au[2].powi(2)).sqrt() * AU_TO_DEBYE;

    Ok((
        DftResult {
            functional: config.functional,
            spin_kind: SpinKind::Restricted,
            n_electrons: 2 * n_occ,
            n_alpha: n_occ,
            n_beta: n_occ,
            n_basis,
            n_independent: n_indep,
            grid_points: grid.points.len(),
            grid_integrated_electrons: final_ne_grid,
            nuclear_repulsion_ha: e_nn,
            xc_energy_ha: final_xc_energy,
            total_energy_ha: prev_energy,
            converged,
            cycles,
            alpha_orbital_energies_ha: eps,
            beta_orbital_energies_ha: None,
            alpha_mo_coefficients: to_row_major(&mo),
            beta_mo_coefficients: None,
            alpha_density_matrix: to_row_major(&density),
            beta_density_matrix: None,
            mulliken_charges,
            dipole_au,
            dipole_debye,
            ao_cache_note: pre_grid.cache_note,
        },
        DftScfArtifacts { grid, schwarz },
    ))
}

/// Execute Unrestricted Kohn-Sham (UKS) DFT.
pub fn run_uks<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<DftResult>
where
    F: FnMut(&ScfCycleRecord),
{
    run_uks_with_ext(molecule, basis, backend, config, None, cancel, on_cycle)
}

/// Execute UKS DFT with an optional external density-dependent potential (e.g., PCM).
pub fn run_uks_with_ext<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<DftResult>
where
    F: FnMut(&ScfCycleRecord),
{
    let (res, _) =
        run_uks_with_artifacts(molecule, basis, backend, config, ext_pot, cancel, on_cycle)?;
    Ok(res)
}

/// Execute UKS DFT and return both the converged result and reusable grid/Schwarz artifacts.
pub fn run_uks_with_artifacts<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &DftConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    mut on_cycle: F,
) -> Result<(DftResult, DftScfArtifacts)>
where
    F: FnMut(&ScfCycleRecord),
{
    molecule.validate()?;
    let (n_alpha, n_beta) = molecule.spin_electron_counts()?;
    let n_elec = n_alpha + n_beta;
    let n_basis = basis.n_basis();
    let one_e = compute_one_electron_integrals(molecule, basis)?;
    let ortho = {
        let _s =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::SetupAndBasis);
        one_e
            .overlap
            .build_orthogonalizer(config.overlap_threshold)?
    };
    let n_indep = ortho.n_independent;
    let schwarz = SchwarzMatrix::compute(basis)?;
    let sph_mats = precompute_sph_mats(basis);
    let ramp_coarse = if config.grid_ramp && grid_ramp_enabled() {
        coarse_ramp_grid(config.grid)
    } else {
        None
    };
    let mut on_coarse = ramp_coarse.is_some();
    let initial_grid_level = ramp_coarse.unwrap_or(config.grid);
    let mut grid = {
        let _g =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::DftGridBuild);
        MolecularGrid::build(molecule, initial_grid_level)
    };
    let mut pre_grid = {
        let _ao = quantum_types::stage_timers::parallel_scope(
            quantum_types::stage_timers::Stage::AoValuesOnGrid,
        );
        PrecomputedGridAo::build(
            basis,
            &sph_mats,
            &grid.points,
            config.xc_is_gga(),
            config.ao_screen_threshold.unwrap_or(1.0e-12),
            config.ao_cache_budget_bytes,
        )?
    };
    quantum_types::stage_timers::inc_grid(grid.points.len() as u64, pre_grid.batches.len() as u64);
    let mut full_cycles: usize = 0;
    let e_nn = molecule.nuclear_repulsion_energy();

    let mut pa = Matrix64::zeros(n_basis, n_basis);
    let mut pb = Matrix64::zeros(n_basis, n_basis);

    let mut eps_a = vec![0.0; n_indep];
    let mut eps_b = vec![0.0; n_indep];
    let mut ca = Matrix64::zeros(n_basis, n_indep);
    let mut cb = Matrix64::zeros(n_basis, n_indep);
    let mut cycles = Vec::with_capacity(32);
    let mut converged = false;
    let mut prev_energy = 0.0;
    let mut final_xc_energy = 0.0;
    let mut final_ne_grid = 0.0;
    let c_hf = config.xc_hf_fraction();
    let rsh = config.xc_rsh_params();
    let eri_cache = molecular_integrals::try_build_eri_cache(
        basis,
        &schwarz,
        config.eri_threshold,
        None,
        config.eri_cache_budget_bytes,
    )?;
    let rsh_eri_cache = match (rsh, config.eri_cache_budget_bytes) {
        (Some((omega, cx_sr, cx_lr)), Some(total_budget)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
            let used = eri_cache.as_ref().map_or(0, |c| c.bytes_used);
            let rem = total_budget.saturating_sub(used);
            molecular_integrals::try_build_eri_cache(
                basis,
                &schwarz,
                config.eri_threshold,
                Some(omega),
                Some(rem),
            )?
        }
        _ => None,
    };

    let try_reuse = config.reuse_guess.is_some() && scf_core::guess_reuse_enabled();
    let attempts: &[bool] = if try_reuse { &[true, false] } else { &[false] };

    for &use_reuse in attempts {
        let projected = if use_reuse {
            if let Some(ref reuse) = config.reuse_guess {
                let pa_opt = scf_core::project_occupied_orbitals(
                    &reuse.c_occ_alpha,
                    &one_e.overlap,
                    backend,
                )?;
                let pb_opt = match &reuse.c_occ_beta {
                    Some(cb_occ) => {
                        scf_core::project_occupied_orbitals(cb_occ, &one_e.overlap, backend)?
                    }
                    None if n_beta == 0 => Some(Matrix64::zeros(n_basis, 0)),
                    None => None,
                };
                match (pa_opt, pb_opt) {
                    (Some(ca_p), Some(cb_p)) => Some((
                        backend.matmul(&ca_p, &ca_p.transpose())?,
                        backend.matmul(&cb_p, &cb_p.transpose())?,
                    )),
                    _ => None,
                }
            } else {
                None
            }
        } else {
            None
        };
        if use_reuse && projected.is_none() {
            continue;
        }
        (pa, pb) = match projected {
            Some(pair) => pair,
            None => {
                let p_sad = build_sad_density(molecule, basis, backend)?;
                (
                    scale_mat(&p_sad, (n_alpha as f64) / (n_elec as f64)),
                    scale_mat(&p_sad, (n_beta as f64) / (n_elec as f64)),
                )
            }
        };
        eps_a.fill(0.0);
        eps_b.fill(0.0);
        ca = Matrix64::zeros(n_basis, n_indep);
        cb = Matrix64::zeros(n_basis, n_indep);
        let mut diis = DiisExtrapolator::new(config.diis_subspace);
        prev_energy = 0.0;
        cycles.clear();
        converged = false;
        final_xc_energy = 0.0;
        final_ne_grid = 0.0;
        let mut diverged = false;
        let max_attempt_cycles = if use_reuse && config.max_cycles > 32 {
            32
        } else {
            config.max_cycles
        };

        let use_inc_direct = eri_cache.is_none()
            && std::env::var("OPENQC_DIRECT_NON_INCREMENTAL")
                .ok()
                .as_deref()
                != Some("1");
        let mut prev_direct_a: Option<(Matrix64, Matrix64, Matrix64)> = None;
        let mut prev_direct_b: Option<(Matrix64, Matrix64, Matrix64)> = None;
        let mut force_verify_full = false;
        let mut stopped_by_request = false;
        let stop_limit = quantum_types::heartbeat::stop_after_cycles_limit();

        for cycle in 1..=max_attempt_cycles {
            if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
                quantum_types::heartbeat::clear_active_scf_cycle();
                return Err(EngineError::Numerical(
                    "calculation cancelled by caller".into(),
                ));
            }
            quantum_types::heartbeat::set_active_scf_cycle(cycle);
            quantum_types::stage_timers::inc_scf_cycles(1);

            let need_k = c_hf.abs() > 1.0e-15 || rsh.is_some_and(|(_, sr, _)| sr.abs() > 1.0e-15);
            let mut used_full_jk = true;
            let (j_a, k_a, j_b, k_b) = if let Some(ref cache) = eri_cache {
                if need_k {
                    cache.contract_jk_spin_pair(basis, &pa, &pb)?
                } else {
                    let mut p_tot = Matrix64::zeros(n_basis, n_basis);
                    for r in 0..n_basis {
                        for c in 0..n_basis {
                            p_tot.set(r, c, pa.get(r, c) + pb.get(r, c));
                        }
                    }
                    (
                        cache.contract_j(basis, &p_tot)?,
                        Matrix64::zeros(n_basis, n_basis),
                        Matrix64::zeros(n_basis, n_basis),
                        Matrix64::zeros(n_basis, n_basis),
                    )
                }
            } else if use_inc_direct
                && let (Some((prev_pa, prev_ja, prev_ka)), Some((prev_pb, prev_jb, prev_kb))) =
                    (&prev_direct_a, &prev_direct_b)
                && !force_verify_full
                && !(cycle - 1).is_multiple_of(8)
            {
                used_full_jk = false;
                let dpa = sub_mats(&pa, prev_pa);
                let dpb = sub_mats(&pb, prev_pb);
                let (dja, dka) = molecular_integrals::build_jk_direct_screened(
                    basis,
                    &schwarz,
                    &dpa,
                    config.eri_threshold,
                    None,
                    true,
                    need_k,
                )?;
                let (djb, dkb) = molecular_integrals::build_jk_direct_screened(
                    basis,
                    &schwarz,
                    &dpb,
                    config.eri_threshold,
                    None,
                    true,
                    need_k,
                )?;
                let mut ja = prev_ja.clone();
                let mut ka = prev_ka.clone();
                let mut jb = prev_jb.clone();
                let mut kb = prev_kb.clone();
                for r in 0..n_basis {
                    for c in 0..n_basis {
                        ja.set(r, c, ja.get(r, c) + dja.get(r, c));
                        jb.set(r, c, jb.get(r, c) + djb.get(r, c));
                        if need_k {
                            ka.set(r, c, ka.get(r, c) + dka.get(r, c));
                            kb.set(r, c, kb.get(r, c) + dkb.get(r, c));
                        }
                    }
                }
                prev_direct_a = Some((pa.clone(), ja.clone(), ka.clone()));
                prev_direct_b = Some((pb.clone(), jb.clone(), kb.clone()));
                (ja, ka, jb, kb)
            } else {
                force_verify_full = false;
                let (ja, ka) = molecular_integrals::build_jk_direct_screened(
                    basis,
                    &schwarz,
                    &pa,
                    config.eri_threshold,
                    None,
                    true,
                    need_k,
                )?;
                let (jb, kb) = molecular_integrals::build_jk_direct_screened(
                    basis,
                    &schwarz,
                    &pb,
                    config.eri_threshold,
                    None,
                    true,
                    need_k,
                )?;
                if use_inc_direct {
                    prev_direct_a = Some((pa.clone(), ja.clone(), ka.clone()));
                    prev_direct_b = Some((pb.clone(), jb.clone(), kb.clone()));
                }
                (ja, ka, jb, kb)
            };
            let k_lr_ab = match rsh {
                Some((omega, cx_sr, cx_lr)) if (cx_lr - cx_sr).abs() > 1.0e-15 => {
                    let (k_lr_a, k_lr_b) = if let Some(ref rsh_cache) = rsh_eri_cache {
                        (
                            rsh_cache.contract_jk(basis, &pa)?.1,
                            rsh_cache.contract_jk(basis, &pb)?.1,
                        )
                    } else {
                        (
                            build_k_lr_direct(basis, &schwarz, &pa, config.eri_threshold, omega)?,
                            build_k_lr_direct(basis, &schwarz, &pb, config.eri_threshold, omega)?,
                        )
                    };
                    Some((cx_lr - cx_sr, k_lr_a, k_lr_b))
                }
                _ => None,
            };
            let (e_xc, ne_grid, v_xca, v_xcb) = evaluate_vxc_unrestricted_pre(
                &pre_grid,
                basis,
                &sph_mats,
                &pa,
                &pb,
                config.functional,
                config.custom_xc.as_ref().map(|c| c.0.as_ref()),
                backend,
            )?;

            let mut fa = Matrix64::zeros(n_basis, n_basis);
            let mut fb = Matrix64::zeros(n_basis, n_basis);
            let mut p_tot = Matrix64::zeros(n_basis, n_basis);
            let mut e_one_coul_x = 0.0;
            for r in 0..n_basis {
                for c in 0..n_basis {
                    let pa_rc = pa.get(r, c);
                    let pb_rc = pb.get(r, c);
                    let pt_rc = pa_rc + pb_rc;
                    p_tot.set(r, c, pt_rc);
                    let h = one_e.core_hamiltonian.get(r, c);
                    let jt = j_a.get(r, c) + j_b.get(r, c);
                    let ka_lr = k_lr_ab.as_ref().map_or(0.0, |(d, ma, _)| d * ma.get(r, c));
                    let kb_lr = k_lr_ab.as_ref().map_or(0.0, |(d, _, mb)| d * mb.get(r, c));
                    let ka_eff = c_hf * k_a.get(r, c) + ka_lr;
                    let kb_eff = c_hf * k_b.get(r, c) + kb_lr;
                    e_one_coul_x +=
                        pt_rc * (h + 0.5 * jt) - 0.5 * (pa_rc * ka_eff + pb_rc * kb_eff);
                    fa.set(r, c, h + jt - ka_eff + v_xca.get(r, c));
                    fb.set(r, c, h + jt - kb_eff + v_xcb.get(r, c));
                }
            }

            let mut elec_energy = e_one_coul_x + e_xc;
            if let Some(ext) = ext_pot {
                let (e_ext, v_ext) = ext.evaluate(&to_row_major(&p_tot), n_basis)?;
                elec_energy += e_ext;
                let v_mat = Matrix64::from_row_major(n_basis, n_basis, &v_ext)?;
                for r in 0..n_basis {
                    for c in 0..n_basis {
                        let v = v_mat.get(r, c);
                        fa.set(r, c, fa.get(r, c) + v);
                        fb.set(r, c, fb.get(r, c) + v);
                    }
                }
            }
            let total_energy = elec_energy + e_nn;
            let delta_e = if cycle == 1 {
                elec_energy
            } else {
                total_energy - prev_energy
            };

            let fps_a = backend.matmul(&fa, &pa)?.matmul(&one_e.overlap)?;
            let err_a = ortho
                .x
                .transpose()
                .matmul(&sub_mats(&fps_a, &fps_a.transpose()))?
                .matmul(&ortho.x)?;
            let fps_b = backend.matmul(&fb, &pb)?.matmul(&one_e.overlap)?;
            let err_b = ortho
                .x
                .transpose()
                .matmul(&sub_mats(&fps_b, &fps_b.transpose()))?
                .matmul(&ortho.x)?;

            let (maybe_f, max_diis_err) =
                diis.push_and_extrapolate(stack_vert(&fa, &fb), stack_vert(&err_a, &err_b));
            let (fa_s, fb_s) = match maybe_f {
                Some(ref st) => split_vert(st, n_basis),
                None => (fa, fb),
            };

            let (ea, new_ca) = solve_one(&fa_s, &ortho.x, backend)?;
            let (eb, new_cb) = solve_one(&fb_s, &ortho.x, backend)?;
            let new_pa = build_occ_dens(&new_ca, n_alpha, backend)?;
            let new_pb = build_occ_dens(&new_cb, n_beta, backend)?;
            let rms_dp = 0.5 * (rms_diff(&new_pa, &pa) + rms_diff(&new_pb, &pb));

            let rec = ScfCycleRecord {
                cycle,
                electronic_energy_ha: elec_energy,
                total_energy_ha: total_energy,
                delta_energy_ha: delta_e,
                rms_density_change: rms_dp,
                max_diis_error: max_diis_err,
            };
            on_cycle(&rec);
            cycles.push(rec);

            eps_a = ea;
            eps_b = eb;
            ca = new_ca;
            cb = new_cb;
            pa = new_pa;
            pb = new_pb;
            prev_energy = total_energy;
            final_xc_energy = e_xc;
            final_ne_grid = ne_grid;

            if stop_limit.is_some_and(|n| cycle >= n) {
                stopped_by_request = true;
                eprintln!("stopped after {cycle} cycles by request (E={total_energy:.12} Eh)");
                break;
            }

            if on_coarse {
                if cycle >= 2 && (delta_e.abs() < 1.0e-3 && rms_dp < 1.0e-3 || cycle >= 6) {
                    grid = {
                        let _g = quantum_types::stage_timers::scope(
                            quantum_types::stage_timers::Stage::DftGridBuild,
                        );
                        MolecularGrid::build(molecule, config.grid)
                    };
                    pre_grid = {
                        let _ao = quantum_types::stage_timers::parallel_scope(
                            quantum_types::stage_timers::Stage::AoValuesOnGrid,
                        );
                        PrecomputedGridAo::build(
                            basis,
                            &sph_mats,
                            &grid.points,
                            config.xc_is_gga(),
                            config.ao_screen_threshold.unwrap_or(1.0e-12),
                            config.ao_cache_budget_bytes,
                        )?
                    };
                    quantum_types::stage_timers::inc_grid(
                        grid.points.len() as u64,
                        pre_grid.batches.len() as u64,
                    );
                    on_coarse = false;
                    full_cycles = 0;
                    diis = DiisExtrapolator::new(config.diis_subspace);
                }
            } else {
                full_cycles += 1;
                let e_ok = delta_e.abs() < config.energy_tol;
                let d_ok = !config.require_density_rms || rms_dp < config.density_rms_tol;
                let c_ok = config.commutator_tol.is_none_or(|tol| max_diis_err < tol);
                if full_cycles >= 2 && cycle > 1 && e_ok && d_ok && c_ok {
                    if !used_full_jk {
                        // Verify convergence against a full non-incremental Fock build.
                        force_verify_full = true;
                    } else {
                        converged = true;
                        break;
                    }
                }
            }
            if use_reuse
                && (!total_energy.is_finite() || ((2..=4).contains(&cycle) && delta_e > 0.25))
            {
                diverged = true;
                break;
            }
        }

        if !stopped_by_request && use_reuse && (diverged || !converged) {
            continue;
        }
        break;
    }

    if !converged && quantum_types::heartbeat::stop_after_cycles_limit().is_none() {
        return Err(EngineError::Numerical(format!(
            "UKS DFT failed to converge within {} cycles",
            config.max_cycles
        )));
    }

    let mut p_tot = Matrix64::zeros(n_basis, n_basis);
    for r in 0..n_basis {
        for c in 0..n_basis {
            p_tot.set(r, c, pa.get(r, c) + pb.get(r, c));
        }
    }
    let ps = p_tot.matmul(&one_e.overlap)?;
    let mut mulliken_charges: Vec<f64> = molecule.atoms.iter().map(|a| a.nuclear_charge).collect();
    for bf in &basis.functions {
        mulliken_charges[bf.atom_index] -= ps.get(bf.index, bf.index);
    }
    let nuc = molecule.nuclear_dipole_au();
    let dipole_au = [
        nuc[0] - p_tot.frobenius_dot(&one_e.dipole_x)?,
        nuc[1] - p_tot.frobenius_dot(&one_e.dipole_y)?,
        nuc[2] - p_tot.frobenius_dot(&one_e.dipole_z)?,
    ];
    let dipole_debye =
        (dipole_au[0].powi(2) + dipole_au[1].powi(2) + dipole_au[2].powi(2)).sqrt() * AU_TO_DEBYE;

    Ok((
        DftResult {
            functional: config.functional,
            spin_kind: SpinKind::Unrestricted,
            n_electrons: n_elec,
            n_alpha,
            n_beta,
            n_basis,
            n_independent: n_indep,
            grid_points: grid.points.len(),
            grid_integrated_electrons: final_ne_grid,
            nuclear_repulsion_ha: e_nn,
            xc_energy_ha: final_xc_energy,
            total_energy_ha: prev_energy,
            converged,
            cycles,
            alpha_orbital_energies_ha: eps_a,
            beta_orbital_energies_ha: Some(eps_b),
            alpha_mo_coefficients: to_row_major(&ca),
            beta_mo_coefficients: Some(to_row_major(&cb)),
            alpha_density_matrix: to_row_major(&pa),
            beta_density_matrix: Some(to_row_major(&pb)),
            mulliken_charges,
            dipole_au,
            dipole_debye,
            ao_cache_note: pre_grid.cache_note,
        },
        DftScfArtifacts { grid, schwarz },
    ))
}

/// Conservative radial cutoff per shell: for all distances `r >= r_cut` from the shell
/// center, all basis function values (and gradients/Hessians when requested) are strictly `< tol`.
pub(crate) fn shell_cutoff_radii(
    basis: &BasisSet,
    tol: f64,
    need_grad: bool,
    need_hess: bool,
) -> Vec<f64> {
    if tol <= 0.0 || !tol.is_finite() {
        return vec![f64::INFINITY; basis.shells.len()];
    }
    basis
        .shells
        .iter()
        .map(|shell| {
            let l = shell.angular_momentum.0;
            let l_i = i32::from(l);
            let tuples = cartesian_tuples(l);
            let mut max_norms = Vec::with_capacity(shell.primitives.len());
            for prim in &shell.primitives {
                let mut mnorm = 0.0_f64;
                for &[lx, ly, lz] in &tuples {
                    mnorm = mnorm.max(cartesian_normalization(prim.exponent, lx, ly, lz));
                }
                let sph_scale = if shell.is_spherical && l >= 2 {
                    (tuples.len() as f64).sqrt()
                } else {
                    1.0
                };
                max_norms.push(prim.coefficient.abs() * mnorm * sph_scale);
            }
            let min_alpha = shell
                .primitives
                .iter()
                .map(|p| p.exponent)
                .fold(f64::INFINITY, f64::min);
            let envelope = |r: f64| -> f64 {
                let r2 = r * r;
                let mut sum = 0.0;
                for (prim, &amp) in shell.primitives.iter().zip(max_norms.iter()) {
                    let e = (-prim.exponent * r2).exp();
                    let rl = if l == 0 { 1.0 } else { r.powi(l_i) };
                    let mut val = amp * rl * e;
                    if need_grad {
                        let gl = if l > 0 {
                            f64::from(l) * r.powi(l_i - 1)
                        } else {
                            0.0
                        };
                        val = val.max(amp * (gl + 2.0 * prim.exponent * r * rl) * e);
                    }
                    if need_hess {
                        let hl = if l > 1 {
                            f64::from(l) * f64::from(l - 1) * r.powi(l_i - 2)
                        } else {
                            0.0
                        };
                        let mid = (4.0 * f64::from(l) + 2.0) * prim.exponent * rl;
                        let hi = 4.0 * prim.exponent * prim.exponent * r2 * rl;
                        val = val.max(amp * (hl + mid + hi) * e);
                    }
                    sum += val;
                }
                sum
            };
            let r_peak = if min_alpha > 0.0 {
                (f64::from(l + 2) / (2.0 * min_alpha)).sqrt()
            } else {
                0.0
            };
            let mut r_hi = r_peak.max(0.5);
            while r_hi < 200.0 && envelope(r_hi) >= tol {
                r_hi *= 1.5;
            }
            let mut r_lo = r_peak;
            for _ in 0..16 {
                let mid = 0.5 * (r_lo + r_hi);
                if envelope(mid) < tol {
                    r_hi = mid;
                } else {
                    r_lo = mid;
                }
            }
            r_hi
        })
        .collect()
}

/// 3D spatial cell index over basis shell centers for O(1)-per-batch neighbor queries.
struct ShellSpatialIndex {
    cell_size: f64,
    max_rc: f64,
    cells: std::collections::HashMap<(i32, i32, i32), Vec<usize>>,
    unbounded: Vec<usize>,
}

impl ShellSpatialIndex {
    fn build(basis: &BasisSet, r_cuts: &[f64]) -> Self {
        let cell_size = 4.0_f64;
        let inv = 1.0 / cell_size;
        let mut max_rc = 0.0_f64;
        let mut cells: std::collections::HashMap<(i32, i32, i32), Vec<usize>> =
            std::collections::HashMap::new();
        let mut unbounded = Vec::new();
        for (s_idx, shell) in basis.shells.iter().enumerate() {
            let rc = r_cuts[s_idx];
            if !rc.is_finite() {
                unbounded.push(s_idx);
                continue;
            }
            if rc > max_rc {
                max_rc = rc;
            }
            let c = shell.center_bohr.0;
            let key = (
                (c[0] * inv).floor() as i32,
                (c[1] * inv).floor() as i32,
                (c[2] * inv).floor() as i32,
            );
            cells.entry(key).or_default().push(s_idx);
        }
        Self {
            cell_size,
            max_rc,
            cells,
            unbounded,
        }
    }

    fn active_shells_and_aos(
        &self,
        basis: &BasisSet,
        r_cuts: &[f64],
        coords: &[[f64; 3]],
    ) -> (Vec<usize>, Vec<usize>) {
        // For tiny bases, linear scan is faster than hash lookup.
        if basis.shells.len() <= 64 || self.max_rc > 24.0 {
            return batch_active_shells_and_aos(basis, r_cuts, coords);
        }
        let mut bmin = [f64::INFINITY; 3];
        let mut bmax = [f64::NEG_INFINITY; 3];
        for c in coords {
            for k in 0..3 {
                bmin[k] = bmin[k].min(c[k]);
                bmax[k] = bmax[k].max(c[k]);
            }
        }
        let inv = 1.0 / self.cell_size;
        let x0 = ((bmin[0] - self.max_rc) * inv).floor() as i32;
        let x1 = ((bmax[0] + self.max_rc) * inv).floor() as i32;
        let y0 = ((bmin[1] - self.max_rc) * inv).floor() as i32;
        let y1 = ((bmax[1] + self.max_rc) * inv).floor() as i32;
        let z0 = ((bmin[2] - self.max_rc) * inv).floor() as i32;
        let z1 = ((bmax[2] + self.max_rc) * inv).floor() as i32;

        let mut active_shells: Vec<usize> = self.unbounded.clone();
        for cx in x0..=x1 {
            for cy in y0..=y1 {
                for cz in z0..=z1 {
                    if let Some(list) = self.cells.get(&(cx, cy, cz)) {
                        for &s_idx in list {
                            let rc = r_cuts[s_idx];
                            let c = basis.shells[s_idx].center_bohr.0;
                            let dx = (c[0] - bmax[0]).max(bmin[0] - c[0]).max(0.0);
                            let dy = (c[1] - bmax[1]).max(bmin[1] - c[1]).max(0.0);
                            let dz = (c[2] - bmax[2]).max(bmin[2] - c[2]).max(0.0);
                            if dx * dx + dy * dy + dz * dz <= rc * rc {
                                active_shells.push(s_idx);
                            }
                        }
                    }
                }
            }
        }
        active_shells.sort_unstable();
        let mut active_aos = Vec::new();
        for &s_idx in &active_shells {
            let off = basis.shell_ao_offsets[s_idx];
            let nf = basis.shells[s_idx].n_functions();
            active_aos.extend(off..off + nf);
        }
        (active_shells, active_aos)
    }
}

/// Active shells & AO column indices for a spatially compact batch of grid points.
pub(crate) fn batch_active_shells_and_aos(
    basis: &BasisSet,
    r_cuts: &[f64],
    coords: &[[f64; 3]],
) -> (Vec<usize>, Vec<usize>) {
    let mut bmin = [f64::INFINITY; 3];
    let mut bmax = [f64::NEG_INFINITY; 3];
    for c in coords {
        for k in 0..3 {
            bmin[k] = bmin[k].min(c[k]);
            bmax[k] = bmax[k].max(c[k]);
        }
    }
    let mut active_shells = Vec::new();
    let mut active_aos = Vec::new();
    for (s_idx, shell) in basis.shells.iter().enumerate() {
        let rc = r_cuts[s_idx];
        if rc.is_finite() {
            let c = shell.center_bohr.0;
            let dx = (c[0] - bmax[0]).max(bmin[0] - c[0]).max(0.0);
            let dy = (c[1] - bmax[1]).max(bmin[1] - c[1]).max(0.0);
            let dz = (c[2] - bmax[2]).max(bmin[2] - c[2]).max(0.0);
            if dx * dx + dy * dy + dz * dz > rc * rc {
                continue;
            }
        }
        active_shells.push(s_idx);
        let off = basis.shell_ao_offsets[s_idx];
        let nf = shell.n_functions();
        active_aos.extend(off..off + nf);
    }
    (active_shells, active_aos)
}

struct GridBatchAo {
    weights: Vec<f64>,
    active_aos: Vec<usize>,
    phi: Vec<f64>,
    gx: Option<Vec<f64>>,
    gy: Option<Vec<f64>>,
    gz: Option<Vec<f64>>,
}

struct GridBatchRecompute {
    coords: Vec<[f64; 3]>,
    weights: Vec<f64>,
    active_shells: Vec<usize>,
    active_aos: Vec<usize>,
    need_grad: bool,
}

enum GridBatchStorage {
    Cached(GridBatchAo),
    Recompute(GridBatchRecompute),
}

struct PrecompPrim {
    exp: f64,
    two_exp: f64,
    /// `prim.coefficient * cartesian_normalization(prim.exponent, lx, ly, lz)` per Cartesian component.
    coeff_norm: Vec<f64>,
    /// Fast scalar `coeff_norm[0]` (for `s`, `p`, and diagonal `d` `xx/yy/zz`).
    cn0: f64,
    /// Fast scalar `coeff_norm[1]` (for off-diagonal `d` `xy/xz/yz`).
    cn_off: f64,
}

struct PrecompShell {
    center: [f64; 3],
    am: u8,
    nf: usize,
    nc: usize,
    tuples: Vec<[u8; 3]>,
    prims: Vec<PrecompPrim>,
    min_exp: f64,
}

impl PrecompShell {
    fn from_shell(shell: &ContractedShell) -> Self {
        let am = shell.angular_momentum.0;
        let tuples = cartesian_tuples(am);
        let nc = tuples.len();
        let mut min_exp = f64::INFINITY;
        let prims = shell
            .primitives
            .iter()
            .map(|prim| {
                min_exp = min_exp.min(prim.exponent);
                let coeff_norm: Vec<f64> = tuples
                    .iter()
                    .map(|&[lx, ly, lz]| {
                        prim.coefficient * cartesian_normalization(prim.exponent, lx, ly, lz)
                    })
                    .collect();
                let cn0 = coeff_norm[0];
                let cn_off = if am == 2 && nc == 6 {
                    coeff_norm[1]
                } else {
                    cn0
                };
                PrecompPrim {
                    exp: prim.exponent,
                    two_exp: 2.0 * prim.exponent,
                    coeff_norm,
                    cn0,
                    cn_off,
                }
            })
            .collect();
        Self {
            center: shell.center_bohr.0,
            am,
            nf: shell.n_functions(),
            nc,
            tuples,
            prims,
            min_exp,
        }
    }
}

struct PrecomputedGridAo {
    n_basis: usize,
    batches: Vec<GridBatchStorage>,
    precomp_shells: Vec<PrecompShell>,
    cache_note: String,
}

impl PrecomputedGridAo {
    fn build(
        basis: &BasisSet,
        sph_mats: &[Option<(usize, usize, Vec<f64>)>],
        points: &[GridPoint],
        need_grad: bool,
        ao_screen_tol: f64,
        budget_bytes: Option<u64>,
    ) -> Result<Self> {
        let chunk_pts = crate::grid::XC_BATCH_SIZE;
        let n = basis.n_basis();
        let r_cuts = shell_cutoff_radii(basis, ao_screen_tol, need_grad, false);
        let spatial_index = ShellSpatialIndex::build(basis, &r_cuts);

        struct BatchPlan<'a> {
            pts: &'a [GridPoint],
            active_shells: Vec<usize>,
            active_aos: Vec<usize>,
            est_bytes: u64,
        }

        let plans: Vec<BatchPlan<'_>> = points
            .par_chunks(chunk_pts)
            .filter_map(|chunk| {
                let coords: Vec<[f64; 3]> = chunk.iter().map(|pt| pt.coords_bohr).collect();
                let (active_shells, active_aos) =
                    spatial_index.active_shells_and_aos(basis, &r_cuts, &coords);
                if active_aos.is_empty() {
                    return None;
                }
                let m = active_aos.len();
                let n_mats = if need_grad { 4_u64 } else { 1_u64 };
                let est_bytes = (chunk.len() as u64)
                    .saturating_mul(m as u64)
                    .saturating_mul(n_mats)
                    .saturating_mul(8);
                Some(BatchPlan {
                    pts: chunk,
                    active_shells,
                    active_aos,
                    est_bytes,
                })
            })
            .collect();

        let budget = budget_bytes.unwrap_or(u64::MAX);
        let mut used_bytes = 0_u64;
        let mut total_needed = 0_u64;
        let mut cached_count = 0_usize;
        let mut m_sum = 0_usize;
        let mut cache_flags = Vec::with_capacity(plans.len());
        for pl in &plans {
            total_needed = total_needed.saturating_add(pl.est_bytes);
            m_sum += pl.active_aos.len();
            if used_bytes.saturating_add(pl.est_bytes) <= budget {
                used_bytes = used_bytes.saturating_add(pl.est_bytes);
                cached_count += 1;
                cache_flags.push(true);
            } else {
                cache_flags.push(false);
            }
        }

        let total_batches = plans.len();
        quantum_types::stage_timers::record_ao_cache_decision(
            cached_count,
            total_batches,
            total_needed,
            budget,
        );
        let precomp_shells: Vec<PrecompShell> =
            basis.shells.iter().map(PrecompShell::from_shell).collect();
        let avg_m = if total_batches > 0 {
            m_sum as f64 / total_batches as f64
        } else {
            0.0
        };
        let cache_note = if cached_count == total_batches {
            format!(
                "AO-on-grid cache: cached {cached_count}/{total_batches} batches ({:.2} MB, compact m_avg={avg_m:.1}/{n})",
                used_bytes as f64 / (1024.0 * 1024.0)
            )
        } else {
            let msg = format!(
                "AO-on-grid cache: cached {cached_count}/{total_batches} batches ({:.2} MB / budget {:.2} MB, needed {:.2} MB); recomputing {} batches on the fly",
                used_bytes as f64 / (1024.0 * 1024.0),
                budget as f64 / (1024.0 * 1024.0),
                total_needed as f64 / (1024.0 * 1024.0),
                total_batches - cached_count
            );
            eprintln!("{msg}");
            msg
        };

        let hb_ao = quantum_types::heartbeat::StageHeartbeat::start(
            "AO cache decision & build",
            Some(total_batches as u64),
            &format!(
                "{cached_count}/{total_batches} cached, need {:.1} MB / budget {:.1} MB",
                total_needed as f64 / (1024.0 * 1024.0),
                budget as f64 / (1024.0 * 1024.0)
            ),
        );
        let batches: Vec<GridBatchStorage> = plans
            .into_par_iter()
            .zip(cache_flags.into_par_iter())
            .filter_map(|(pl, do_cache)| {
                let _ao_busy = quantum_types::stage_timers::thread_busy_scope(
                    quantum_types::stage_timers::Stage::AoValuesOnGrid,
                );
                hb_ao.inc(1);
                let p = pl.pts.len();
                let m = pl.active_aos.len();
                if do_cache {
                    let mut weights = Vec::with_capacity(p);
                    let mut phi = vec![0.0_f64; p * m];
                    let mut gx = if need_grad {
                        vec![0.0_f64; p * m]
                    } else {
                        Vec::new()
                    };
                    let mut gy = if need_grad {
                        vec![0.0_f64; p * m]
                    } else {
                        Vec::new()
                    };
                    let mut gz = if need_grad {
                        vec![0.0_f64; p * m]
                    } else {
                        Vec::new()
                    };
                    let mut kept = 0_usize;
                    for pt in pl.pts {
                        let row = kept * m;
                        eval_active_ao_and_grad_fast(
                            pt.coords_bohr,
                            &precomp_shells,
                            sph_mats,
                            &pl.active_shells,
                            need_grad,
                            &mut phi[row..row + m],
                            if need_grad {
                                &mut gx[row..row + m]
                            } else {
                                &mut []
                            },
                            if need_grad {
                                &mut gy[row..row + m]
                            } else {
                                &mut []
                            },
                            if need_grad {
                                &mut gz[row..row + m]
                            } else {
                                &mut []
                            },
                        );
                        let max_phi = phi[row..row + m]
                            .iter()
                            .fold(0.0_f64, |mx, &v| mx.max(v.abs()));
                        if max_phi < 1.0e-13 {
                            continue;
                        }
                        weights.push(pt.weight);
                        kept += 1;
                    }
                    if kept == 0 {
                        return None;
                    }
                    phi.truncate(kept * m);
                    if need_grad {
                        gx.truncate(kept * m);
                        gy.truncate(kept * m);
                        gz.truncate(kept * m);
                    }
                    if quantum_types::stage_timers::xc_stats_enabled() {
                        let mut ao_sub = count_subnormals(&phi);
                        if need_grad {
                            ao_sub += count_subnormals(&gx);
                            ao_sub += count_subnormals(&gy);
                            ao_sub += count_subnormals(&gz);
                        }
                        quantum_types::stage_timers::record_ao_subnormals(ao_sub);
                    }
                    Some(GridBatchStorage::Cached(GridBatchAo {
                        weights,
                        active_aos: pl.active_aos,
                        phi,
                        gx: if need_grad { Some(gx) } else { None },
                        gy: if need_grad { Some(gy) } else { None },
                        gz: if need_grad { Some(gz) } else { None },
                    }))
                } else {
                    let mut coords = Vec::with_capacity(p);
                    let mut weights = Vec::with_capacity(p);
                    for pt in pl.pts {
                        coords.push(pt.coords_bohr);
                        weights.push(pt.weight);
                    }
                    Some(GridBatchStorage::Recompute(GridBatchRecompute {
                        coords,
                        weights,
                        active_shells: pl.active_shells,
                        active_aos: pl.active_aos,
                        need_grad,
                    }))
                }
            })
            .collect();

        Ok(Self {
            n_basis: n,
            batches,
            precomp_shells,
            cache_note,
        })
    }
}

#[derive(Default)]
struct XcThreadScratch {
    phi: Vec<f64>,
    gx: Vec<f64>,
    gy: Vec<f64>,
    gz: Vec<f64>,
    da_sub: Vec<f64>,
    db_sub: Vec<f64>,
    t_a: Vec<f64>,
    t_b: Vec<f64>,
    ux: Vec<f64>,
    uy: Vec<f64>,
    uz: Vec<f64>,
    ya: Vec<f64>,
    yb: Vec<f64>,
    z_tau: Vec<f64>,
    ma: Vec<f64>,
    mb: Vec<f64>,
    rho_a: Vec<f64>,
    rho_b: Vec<f64>,
    gax: Vec<f64>,
    gay: Vec<f64>,
    gaz: Vec<f64>,
    gbx: Vec<f64>,
    gby: Vec<f64>,
    gbz: Vec<f64>,
    tau_a: Vec<f64>,
    tau_b: Vec<f64>,
    tau_wa: Vec<f64>,
    tau_wb: Vec<f64>,
}

struct XcThreadState {
    e_tot: f64,
    ne_tot: f64,
    va_acc: Vec<f64>,
    vb_acc: Vec<f64>,
    scratch: XcThreadScratch,
}

impl XcThreadState {
    fn new(n: usize, polarized: bool) -> Self {
        Self {
            e_tot: 0.0,
            ne_tot: 0.0,
            va_acc: vec![0.0_f64; n * n],
            vb_acc: if polarized {
                vec![0.0_f64; n * n]
            } else {
                Vec::new()
            },
            scratch: XcThreadScratch::default(),
        }
    }
}

fn evaluate_vxc_restricted_pre(
    pre: &PrecomputedGridAo,
    basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    density: &Matrix64,
    func: XcFunctional,
    custom: Option<&dyn XcFunctionalSpec>,
    _backend: &dyn ComputeBackend,
) -> Result<(f64, f64, Matrix64)> {
    let half_d = scale_mat(density, 0.5);
    let (e_xc, ne_grid, va, _) =
        evaluate_vxc_spin_pair_pre(pre, basis, sph_mats, &half_d, &half_d, func, custom, false)?;
    Ok((e_xc, ne_grid, va))
}

#[allow(clippy::too_many_arguments)]
fn evaluate_vxc_unrestricted_pre(
    pre: &PrecomputedGridAo,
    basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    pa: &Matrix64,
    pb: &Matrix64,
    func: XcFunctional,
    custom: Option<&dyn XcFunctionalSpec>,
    _backend: &dyn ComputeBackend,
) -> Result<(f64, f64, Matrix64, Matrix64)> {
    let (e_xc, ne_grid, va, vb_opt) =
        evaluate_vxc_spin_pair_pre(pre, basis, sph_mats, pa, pb, func, custom, true)?;
    let vb = vb_opt.unwrap_or_else(|| Matrix64::zeros(pre.n_basis, pre.n_basis));
    Ok((e_xc, ne_grid, va, vb))
}

#[inline]
fn gather_submatrix(mat: &Matrix64, active: &[usize], out: &mut [f64]) {
    let m = active.len();
    for (r, &gr) in active.iter().enumerate() {
        let row_off = r * m;
        for (c, &gc) in active.iter().enumerate() {
            out[row_off + c] = mat.get(gr, gc);
        }
    }
}

#[inline]
fn scatter_sym_add(ma: &[f64], active: &[usize], n: usize, acc: &mut [f64]) {
    let m = active.len();
    for r in 0..m {
        let gr = active[r];
        let val_diag = ma[r * m + r] + ma[r * m + r];
        acc[gr * n + gr] += val_diag;
        for c in (r + 1)..m {
            let gc = active[c];
            let val = ma[r * m + c] + ma[c * m + r];
            acc[gr * n + gc] += val;
            acc[gc * n + gr] += val;
        }
    }
}

#[inline]
fn scatter_add(ma: &[f64], active: &[usize], n: usize, acc: &mut [f64]) {
    let m = active.len();
    for (r, &gr) in active.iter().enumerate() {
        let dst = gr * n;
        let src = r * m;
        for (c, &gc) in active.iter().enumerate() {
            acc[dst + gc] += ma[src + c];
        }
    }
}

#[inline]
fn row_dot_slice(p: usize, m: usize, a: &[f64], b: &[f64], out: &mut [f64]) {
    for (g, slot) in out.iter_mut().enumerate().take(p) {
        let off = g * m;
        let mut s = 0.0;
        for u in 0..m {
            s += a[off + u] * b[off + u];
        }
        *slot = s;
    }
}

/// Optional override for the XC density skip threshold via `OPENQC_RHO_CUTOFF=<value>`.
#[inline]
pub fn xc_rho_cutoff() -> Option<f64> {
    static CUTOFF: std::sync::OnceLock<Option<f64>> = std::sync::OnceLock::new();
    *CUTOFF.get_or_init(|| {
        std::env::var("OPENQC_RHO_CUTOFF")
            .ok()
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v >= 0.0)
    })
}

#[inline]
fn count_subnormals(slice: &[f64]) -> u64 {
    let mut n = 0_u64;
    for &v in slice {
        if v.is_subnormal() {
            n += 1;
        }
    }
    n
}

#[cfg(target_arch = "x86_64")]
pub(crate) fn has_avx2_fma() -> bool {
    static HAS: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *HAS.get_or_init(|| {
        if std::env::var("OPENQC_NO_AVX2").as_deref() == Ok("1") {
            return false;
        }
        std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma")
    })
}

#[allow(clippy::too_many_arguments)]
fn eval_batch_vxc_into(
    storage: &GridBatchStorage,
    precomp_shells: &[PrecompShell],
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    n: usize,
    da: &Matrix64,
    db: &Matrix64,
    func: XcFunctional,
    custom: Option<&dyn XcFunctionalSpec>,
    polarized: bool,
    state: &mut XcThreadState,
) {
    #[cfg(target_arch = "x86_64")]
    if has_avx2_fma() {
        // SAFETY: `has_avx2_fma()` verified `avx2` and `fma` CPU features at startup.
        unsafe {
            eval_batch_vxc_into_avx2(
                storage,
                precomp_shells,
                sph_mats,
                n,
                da,
                db,
                func,
                custom,
                polarized,
                state,
            );
        }
        return;
    }
    eval_batch_vxc_into_generic(
        storage,
        precomp_shells,
        sph_mats,
        n,
        da,
        db,
        func,
        custom,
        polarized,
        state,
    );
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn eval_batch_vxc_into_avx2(
    storage: &GridBatchStorage,
    precomp_shells: &[PrecompShell],
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    n: usize,
    da: &Matrix64,
    db: &Matrix64,
    func: XcFunctional,
    custom: Option<&dyn XcFunctionalSpec>,
    polarized: bool,
    state: &mut XcThreadState,
) {
    eval_batch_vxc_into_generic(
        storage,
        precomp_shells,
        sph_mats,
        n,
        da,
        db,
        func,
        custom,
        polarized,
        state,
    );
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn eval_batch_vxc_into_generic(
    storage: &GridBatchStorage,
    precomp_shells: &[PrecompShell],
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    n: usize,
    da: &Matrix64,
    db: &Matrix64,
    func: XcFunctional,
    custom: Option<&dyn XcFunctionalSpec>,
    polarized: bool,
    state: &mut XcThreadState,
) {
    let need_grad = custom.map_or_else(|| func.is_gga(), |c| c.is_gga());
    let is_meta = custom.map_or_else(|| func.is_meta_gga(), |c| c.is_meta_gga());
    let sc = &mut state.scratch;

    let (weights, active_aos, p, phi, gx_opt, gy_opt, gz_opt) = match storage {
        GridBatchStorage::Cached(b) => (
            b.weights.as_slice(),
            b.active_aos.as_slice(),
            b.weights.len(),
            b.phi.as_slice(),
            b.gx.as_deref(),
            b.gy.as_deref(),
            b.gz.as_deref(),
        ),
        GridBatchStorage::Recompute(rec) => {
            let p_raw = rec.weights.len();
            let m = rec.active_aos.len();
            sc.phi.resize(p_raw * m, 0.0);
            if rec.need_grad {
                sc.gx.resize(p_raw * m, 0.0);
                sc.gy.resize(p_raw * m, 0.0);
                sc.gz.resize(p_raw * m, 0.0);
            }
            for (g, &coords) in rec.coords.iter().enumerate() {
                let row = g * m;
                eval_active_ao_and_grad_fast(
                    coords,
                    precomp_shells,
                    sph_mats,
                    &rec.active_shells,
                    rec.need_grad,
                    &mut sc.phi[row..row + m],
                    if rec.need_grad {
                        &mut sc.gx[row..row + m]
                    } else {
                        &mut []
                    },
                    if rec.need_grad {
                        &mut sc.gy[row..row + m]
                    } else {
                        &mut []
                    },
                    if rec.need_grad {
                        &mut sc.gz[row..row + m]
                    } else {
                        &mut []
                    },
                );
            }
            (
                rec.weights.as_slice(),
                rec.active_aos.as_slice(),
                p_raw,
                &sc.phi[..p_raw * m],
                if rec.need_grad {
                    Some(&sc.gx[..p_raw * m])
                } else {
                    None
                },
                if rec.need_grad {
                    Some(&sc.gy[..p_raw * m])
                } else {
                    None
                },
                if rec.need_grad {
                    Some(&sc.gz[..p_raw * m])
                } else {
                    None
                },
            )
        }
    };

    let m = active_aos.len();
    if p == 0 || m == 0 {
        return;
    }

    sc.da_sub.resize(m * m, 0.0);
    gather_submatrix(da, active_aos, &mut sc.da_sub[..m * m]);
    sc.t_a.resize(p * m, 0.0);
    matmul_slice_seq(p, m, m, phi, &sc.da_sub[..m * m], &mut sc.t_a[..p * m]);
    sc.rho_a.resize(p, 0.0);
    row_dot_slice(p, m, phi, &sc.t_a[..p * m], &mut sc.rho_a[..p]);

    if let (Some(gx), Some(gy), Some(gz)) = (gx_opt, gy_opt, gz_opt) {
        sc.gax.resize(p, 0.0);
        sc.gay.resize(p, 0.0);
        sc.gaz.resize(p, 0.0);
        row_dot_slice(p, m, gx, &sc.t_a[..p * m], &mut sc.gax[..p]);
        row_dot_slice(p, m, gy, &sc.t_a[..p * m], &mut sc.gay[..p]);
        row_dot_slice(p, m, gz, &sc.t_a[..p * m], &mut sc.gaz[..p]);
        if is_meta {
            sc.ux.resize(p * m, 0.0);
            sc.uy.resize(p * m, 0.0);
            sc.uz.resize(p * m, 0.0);
            matmul_slice_seq(p, m, m, gx, &sc.da_sub[..m * m], &mut sc.ux[..p * m]);
            matmul_slice_seq(p, m, m, gy, &sc.da_sub[..m * m], &mut sc.uy[..p * m]);
            matmul_slice_seq(p, m, m, gz, &sc.da_sub[..m * m], &mut sc.uz[..p * m]);
            sc.tau_a.resize(p, 0.0);
            for g in 0..p {
                let off = g * m;
                let mut s = 0.0;
                for u in 0..m {
                    s += gx[off + u] * sc.ux[off + u]
                        + gy[off + u] * sc.uy[off + u]
                        + gz[off + u] * sc.uz[off + u];
                }
                sc.tau_a[g] = 0.5 * s;
            }
        }
    }

    if polarized {
        sc.db_sub.resize(m * m, 0.0);
        gather_submatrix(db, active_aos, &mut sc.db_sub[..m * m]);
        sc.t_b.resize(p * m, 0.0);
        matmul_slice_seq(p, m, m, phi, &sc.db_sub[..m * m], &mut sc.t_b[..p * m]);
        sc.rho_b.resize(p, 0.0);
        row_dot_slice(p, m, phi, &sc.t_b[..p * m], &mut sc.rho_b[..p]);
        if let (Some(gx), Some(gy), Some(gz)) = (gx_opt, gy_opt, gz_opt) {
            sc.gbx.resize(p, 0.0);
            sc.gby.resize(p, 0.0);
            sc.gbz.resize(p, 0.0);
            row_dot_slice(p, m, gx, &sc.t_b[..p * m], &mut sc.gbx[..p]);
            row_dot_slice(p, m, gy, &sc.t_b[..p * m], &mut sc.gby[..p]);
            row_dot_slice(p, m, gz, &sc.t_b[..p * m], &mut sc.gbz[..p]);
            if is_meta {
                sc.ux.resize(p * m, 0.0);
                sc.uy.resize(p * m, 0.0);
                sc.uz.resize(p * m, 0.0);
                matmul_slice_seq(p, m, m, gx, &sc.db_sub[..m * m], &mut sc.ux[..p * m]);
                matmul_slice_seq(p, m, m, gy, &sc.db_sub[..m * m], &mut sc.uy[..p * m]);
                matmul_slice_seq(p, m, m, gz, &sc.db_sub[..m * m], &mut sc.uz[..p * m]);
                sc.tau_b.resize(p, 0.0);
                for g in 0..p {
                    let off = g * m;
                    let mut s = 0.0;
                    for u in 0..m {
                        s += gx[off + u] * sc.ux[off + u]
                            + gy[off + u] * sc.uy[off + u]
                            + gz[off + u] * sc.uz[off + u];
                    }
                    sc.tau_b[g] = 0.5 * s;
                }
            }
        }
    }

    sc.ya.resize(p * m, 0.0);
    if polarized {
        sc.yb.resize(p * m, 0.0);
    }
    if is_meta {
        sc.tau_wa.resize(p, 0.0);
        if polarized {
            sc.tau_wb.resize(p, 0.0);
        }
    }

    let stats_on = quantum_types::stage_timers::xc_stats_enabled();
    let rho_cutoff = xc_rho_cutoff().unwrap_or(1.0e-18);
    let mut st_eval = 0_u64;
    let mut st_skip = 0_u64;
    let mut st_r10 = 0_u64;
    let mut st_r12 = 0_u64;
    let mut st_r14 = 0_u64;
    let mut st_r16 = 0_u64;
    let mut st_in_sub = 0_u64;
    let mut st_out_sub = 0_u64;
    if stats_on && matches!(storage, GridBatchStorage::Recompute(_)) {
        let mut ao_sub = count_subnormals(phi);
        if let (Some(gx), Some(gy), Some(gz)) = (gx_opt, gy_opt, gz_opt) {
            ao_sub += count_subnormals(gx) + count_subnormals(gy) + count_subnormals(gz);
        }
        quantum_types::stage_timers::record_ao_subnormals(ao_sub);
    }

    let custom_batch: Option<Vec<XcPointOutput>> = custom.map(|c| {
        let mut ra_b = vec![0.0_f64; p];
        let mut rb_b = vec![0.0_f64; p];
        let mut gaa_b = vec![0.0_f64; p];
        let mut gab_b = vec![0.0_f64; p];
        let mut gbb_b = vec![0.0_f64; p];
        let mut ta_b = vec![0.0_f64; p];
        let mut tb_b = vec![0.0_f64; p];
        for g in 0..p {
            let ra = sc.rho_a[g];
            let rb = if polarized { sc.rho_b[g] } else { ra };
            if ra + rb < rho_cutoff {
                continue;
            }
            ra_b[g] = ra;
            rb_b[g] = rb;
            if need_grad {
                let ga = [2.0 * sc.gax[g], 2.0 * sc.gay[g], 2.0 * sc.gaz[g]];
                let gb = if polarized {
                    [2.0 * sc.gbx[g], 2.0 * sc.gby[g], 2.0 * sc.gbz[g]]
                } else {
                    ga
                };
                gaa_b[g] = ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2];
                gab_b[g] = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
                gbb_b[g] = gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2];
            }
            if is_meta {
                ta_b[g] = sc.tau_a[g];
                tb_b[g] = if polarized { sc.tau_b[g] } else { ta_b[g] };
            }
        }
        let mut out = vec![XcPointOutput::default(); p];
        c.evaluate_batch(&ra_b, &rb_b, &gaa_b, &gab_b, &gbb_b, &ta_b, &tb_b, &mut out);
        out
    });

    for g in 0..p {
        let w = weights[g];
        let ra = sc.rho_a[g];
        let rb = if polarized { sc.rho_b[g] } else { ra };
        let rho_tot = ra + rb;
        state.ne_tot += w * rho_tot;
        if stats_on {
            if rho_tot < 1.0e-10 {
                st_r10 += 1;
            }
            if rho_tot < 1.0e-12 {
                st_r12 += 1;
            }
            if rho_tot < 1.0e-14 {
                st_r14 += 1;
            }
            if rho_tot < 1.0e-16 {
                st_r16 += 1;
            }
        }
        let row_off = g * m;
        if rho_tot < rho_cutoff {
            if stats_on {
                st_skip += 1;
            }
            sc.ya[row_off..row_off + m].fill(0.0);
            if polarized {
                sc.yb[row_off..row_off + m].fill(0.0);
            }
            if is_meta {
                sc.tau_wa[g] = 0.0;
                if polarized {
                    sc.tau_wb[g] = 0.0;
                }
            }
            continue;
        }
        let (gra, grb, gaa, gab, gbb) = if need_grad {
            let ga = [2.0 * sc.gax[g], 2.0 * sc.gay[g], 2.0 * sc.gaz[g]];
            let gb = if polarized {
                [2.0 * sc.gbx[g], 2.0 * sc.gby[g], 2.0 * sc.gbz[g]]
            } else {
                ga
            };
            let aa = ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2];
            let ab = ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2];
            let bb = gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2];
            (ga, gb, aa, ab, bb)
        } else {
            ([0.0; 3], [0.0; 3], 0.0, 0.0, 0.0)
        };
        let ta_val = if is_meta { sc.tau_a[g] } else { 0.0 };
        let tb_val = if is_meta {
            if polarized { sc.tau_b[g] } else { ta_val }
        } else {
            0.0
        };

        let xc = match custom_batch {
            Some(ref v) => v[g],
            None => evaluate_xc_point_meta(func, ra, rb, gaa, gab, gbb, ta_val, tb_val),
        };
        if stats_on {
            st_eval += 1;
            st_in_sub += u64::from(ra.is_subnormal())
                + u64::from(rb.is_subnormal())
                + u64::from(gaa.is_subnormal())
                + u64::from(gab.is_subnormal())
                + u64::from(gbb.is_subnormal())
                + u64::from(ta_val.is_subnormal())
                + u64::from(tb_val.is_subnormal());
            st_out_sub += u64::from(xc.e_xc.is_subnormal())
                + u64::from(xc.v_rho_alpha.is_subnormal())
                + u64::from(xc.v_rho_beta.is_subnormal())
                + u64::from(xc.v_gamma_aa.is_subnormal())
                + u64::from(xc.v_gamma_ab.is_subnormal())
                + u64::from(xc.v_gamma_bb.is_subnormal())
                + u64::from(xc.v_tau_alpha.is_subnormal())
                + u64::from(xc.v_tau_beta.is_subnormal());
        }
        state.e_tot += w * xc.e_xc;
        if is_meta {
            sc.tau_wa[g] = 0.5 * w * xc.v_tau_alpha;
            if polarized {
                sc.tau_wb[g] = 0.5 * w * xc.v_tau_beta;
            }
        }

        let half_w_va = 0.5 * w * xc.v_rho_alpha;
        if let (Some(gx), Some(gy), Some(gz)) = (gx_opt, gy_opt, gz_opt) {
            let caa_x = w * (2.0 * xc.v_gamma_aa * gra[0] + xc.v_gamma_ab * grb[0]);
            let caa_y = w * (2.0 * xc.v_gamma_aa * gra[1] + xc.v_gamma_ab * grb[1]);
            let caa_z = w * (2.0 * xc.v_gamma_aa * gra[2] + xc.v_gamma_ab * grb[2]);
            for u in 0..m {
                let idx = row_off + u;
                sc.ya[idx] =
                    half_w_va * phi[idx] + caa_x * gx[idx] + caa_y * gy[idx] + caa_z * gz[idx];
            }
            if polarized {
                let half_w_vb = 0.5 * w * xc.v_rho_beta;
                let cbb_x = w * (2.0 * xc.v_gamma_bb * grb[0] + xc.v_gamma_ab * gra[0]);
                let cbb_y = w * (2.0 * xc.v_gamma_bb * grb[1] + xc.v_gamma_ab * gra[1]);
                let cbb_z = w * (2.0 * xc.v_gamma_bb * grb[2] + xc.v_gamma_ab * gra[2]);
                for u in 0..m {
                    let idx = row_off + u;
                    sc.yb[idx] =
                        half_w_vb * phi[idx] + cbb_x * gx[idx] + cbb_y * gy[idx] + cbb_z * gz[idx];
                }
            }
        } else {
            for u in 0..m {
                let idx = row_off + u;
                sc.ya[idx] = half_w_va * phi[idx];
            }
            if polarized {
                let half_w_vb = 0.5 * w * xc.v_rho_beta;
                for u in 0..m {
                    let idx = row_off + u;
                    sc.yb[idx] = half_w_vb * phi[idx];
                }
            }
        }
    }
    if stats_on {
        quantum_types::stage_timers::record_xc_stats(
            st_eval, st_skip, st_r10, st_r12, st_r14, st_r16, st_in_sub, st_out_sub,
        );
    }

    sc.ma.resize(m * m, 0.0);
    matmul_at_b_slice_seq(p, m, m, &sc.ya[..p * m], phi, &mut sc.ma[..m * m]);
    scatter_sym_add(&sc.ma[..m * m], active_aos, n, &mut state.va_acc);

    if polarized {
        sc.mb.resize(m * m, 0.0);
        matmul_at_b_slice_seq(p, m, m, &sc.yb[..p * m], phi, &mut sc.mb[..m * m]);
        scatter_sym_add(&sc.mb[..m * m], active_aos, n, &mut state.vb_acc);
    }

    if is_meta && let (Some(gx), Some(gy), Some(gz)) = (gx_opt, gy_opt, gz_opt) {
        sc.z_tau.resize(p * m, 0.0);
        for gmat in [gx, gy, gz] {
            for g in 0..p {
                let s = sc.tau_wa[g];
                let row = g * m;
                if s != 0.0 {
                    for u in 0..m {
                        sc.z_tau[row + u] = s * gmat[row + u];
                    }
                } else {
                    sc.z_tau[row..row + m].fill(0.0);
                }
            }
            matmul_at_b_slice_seq(p, m, m, &sc.z_tau[..p * m], gmat, &mut sc.ma[..m * m]);
            scatter_add(&sc.ma[..m * m], active_aos, n, &mut state.va_acc);
            if polarized {
                for g in 0..p {
                    let s = sc.tau_wb[g];
                    let row = g * m;
                    if s != 0.0 {
                        for u in 0..m {
                            sc.z_tau[row + u] = s * gmat[row + u];
                        }
                    } else {
                        sc.z_tau[row..row + m].fill(0.0);
                    }
                }
                matmul_at_b_slice_seq(p, m, m, &sc.z_tau[..p * m], gmat, &mut sc.mb[..m * m]);
                scatter_add(&sc.mb[..m * m], active_aos, n, &mut state.vb_acc);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn evaluate_vxc_spin_pair_pre(
    pre: &PrecomputedGridAo,
    _basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    da: &Matrix64,
    db: &Matrix64,
    func: XcFunctional,
    custom: Option<&dyn XcFunctionalSpec>,
    polarized: bool,
) -> Result<(f64, f64, Matrix64, Option<Matrix64>)> {
    let _xc_stage = quantum_types::stage_timers::parallel_scope(
        quantum_types::stage_timers::Stage::XcEvaluation,
    );
    let n = pre.n_basis;
    let hb_xc = quantum_types::heartbeat::StageHeartbeat::start(
        "XC pass",
        Some(pre.batches.len() as u64),
        &format!("{} batches", pre.batches.len()),
    );
    let combined = pre
        .batches
        .par_iter()
        .fold(
            || Ok(XcThreadState::new(n, polarized)),
            |acc: Result<XcThreadState>, batch| {
                let mut state = acc?;
                let _busy = quantum_types::stage_timers::thread_busy_scope(
                    quantum_types::stage_timers::Stage::XcEvaluation,
                );
                quantum_types::check_cancelled(None)?;
                eval_batch_vxc_into(
                    batch,
                    &pre.precomp_shells,
                    sph_mats,
                    n,
                    da,
                    db,
                    func,
                    custom,
                    polarized,
                    &mut state,
                );
                hb_xc.inc(1);
                Ok(state)
            },
        )
        .try_reduce(
            || XcThreadState::new(n, polarized),
            |mut a, b| {
                a.e_tot += b.e_tot;
                a.ne_tot += b.ne_tot;
                for i in 0..a.va_acc.len() {
                    a.va_acc[i] += b.va_acc[i];
                }
                for i in 0..a.vb_acc.len() {
                    a.vb_acc[i] += b.vb_acc[i];
                }
                Ok(a)
            },
        )?;

    let va_mat = Matrix64::from_row_major(n, n, &combined.va_acc)?;
    let vb_mat = if polarized {
        Some(Matrix64::from_row_major(n, n, &combined.vb_acc)?)
    } else {
        None
    };
    Ok((combined.e_tot, combined.ne_tot, va_mat, vb_mat))
}

#[allow(clippy::too_many_arguments)]
fn eval_active_ao_and_grad_fast(
    r: [f64; 3],
    shells: &[PrecompShell],
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    active_shells: &[usize],
    need_grad: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
) {
    let mut off = 0_usize;
    for &s_idx in active_shells {
        let shell = &shells[s_idx];
        let nf = shell.nf;
        eval_shell_and_grad_fast(
            r,
            shell,
            sph_mats[s_idx].as_ref(),
            need_grad,
            &mut phi_out[off..off + nf],
            if need_grad {
                &mut gx_out[off..off + nf]
            } else {
                &mut []
            },
            if need_grad {
                &mut gy_out[off..off + nf]
            } else {
                &mut []
            },
            if need_grad {
                &mut gz_out[off..off + nf]
            } else {
                &mut []
            },
        );
        off += nf;
    }
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn eval_shell_and_grad_fast(
    r: [f64; 3],
    shell: &PrecompShell,
    sph: Option<&(usize, usize, Vec<f64>)>,
    need_grad: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
) {
    let dx = r[0] - shell.center[0];
    let dy = r[1] - shell.center[1];
    let dz = r[2] - shell.center[2];
    let r2 = dx * dx + dy * dy + dz * dz;

    if shell.min_exp * r2 > 41.5 {
        phi_out.fill(0.0);
        if need_grad {
            gx_out.fill(0.0);
            gy_out.fill(0.0);
            gz_out.fill(0.0);
        }
        return;
    }

    match shell.am {
        0 => {
            let mut s_rad = 0.0_f64;
            let mut s_two_a = 0.0_f64;
            for prim in &shell.prims {
                let e = (-prim.exp * r2).exp();
                if e < 1.0e-18 {
                    continue;
                }
                let w = prim.cn0 * e;
                s_rad += w;
                if need_grad {
                    s_two_a += w * prim.two_exp;
                }
            }
            phi_out[0] = s_rad;
            if need_grad {
                gx_out[0] = -s_two_a * dx;
                gy_out[0] = -s_two_a * dy;
                gz_out[0] = -s_two_a * dz;
            }
            return;
        }
        1 => {
            let mut s_rad = 0.0_f64;
            let mut s_two_a = 0.0_f64;
            for prim in &shell.prims {
                let e = (-prim.exp * r2).exp();
                if e < 1.0e-18 {
                    continue;
                }
                let w = prim.cn0 * e;
                s_rad += w;
                if need_grad {
                    s_two_a += w * prim.two_exp;
                }
            }
            phi_out[0] = s_rad * dx;
            phi_out[1] = s_rad * dy;
            phi_out[2] = s_rad * dz;
            if need_grad {
                let tdx = s_two_a * dx;
                let tdy = s_two_a * dy;
                let tdz = s_two_a * dz;
                gx_out[0] = s_rad - tdx * dx;
                gx_out[1] = -tdx * dy;
                gx_out[2] = -tdx * dz;
                gy_out[0] = -tdy * dx;
                gy_out[1] = s_rad - tdy * dy;
                gy_out[2] = -tdy * dz;
                gz_out[0] = -tdz * dx;
                gz_out[1] = -tdz * dy;
                gz_out[2] = s_rad - tdz * dz;
            }
            return;
        }
        2 if shell.nc == 6 => {
            let mut s_d = 0.0_f64;
            let mut s_o = 0.0_f64;
            let mut t_d = 0.0_f64;
            let mut t_o = 0.0_f64;
            for prim in &shell.prims {
                let e = (-prim.exp * r2).exp();
                if e < 1.0e-18 {
                    continue;
                }
                let wd = prim.cn0 * e;
                let wo = prim.cn_off * e;
                s_d += wd;
                s_o += wo;
                if need_grad {
                    t_d += wd * prim.two_exp;
                    t_o += wo * prim.two_exp;
                }
            }
            let xx = dx * dx;
            let xy = dx * dy;
            let xz = dx * dz;
            let yy = dy * dy;
            let yz = dy * dz;
            let zz = dz * dz;
            let c_val = [s_d * xx, s_o * xy, s_o * xz, s_d * yy, s_o * yz, s_d * zz];
            let (c_gx, c_gy, c_gz) = if need_grad {
                let tdx_d = t_d * dx;
                let tdy_d = t_d * dy;
                let tdz_d = t_d * dz;
                let tdx_o = t_o * dx;
                let tdy_o = t_o * dy;
                let tdz_o = t_o * dz;
                (
                    [
                        (2.0 * s_d - t_d * xx) * dx,
                        (s_o - tdx_o * dx) * dy,
                        (s_o - tdx_o * dx) * dz,
                        -tdx_d * yy,
                        -tdx_o * yz,
                        -tdx_d * zz,
                    ],
                    [
                        -tdy_d * xx,
                        (s_o - tdy_o * dy) * dx,
                        -tdy_o * xz,
                        (2.0 * s_d - t_d * yy) * dy,
                        (s_o - tdy_o * dy) * dz,
                        -tdy_d * zz,
                    ],
                    [
                        -tdz_d * xx,
                        -tdz_o * xy,
                        (s_o - tdz_o * dz) * dx,
                        -tdz_d * yy,
                        (s_o - tdz_o * dz) * dy,
                        (2.0 * s_d - t_d * zz) * dz,
                    ],
                )
            } else {
                ([0.0; 6], [0.0; 6], [0.0; 6])
            };
            if let Some((n_sph, _, mat)) = sph {
                for i in 0..*n_sph {
                    let row = &mat[i * 6..i * 6 + 6];
                    let mut v = 0.0;
                    let mut vx = 0.0;
                    let mut vy = 0.0;
                    let mut vz = 0.0;
                    for j in 0..6 {
                        let m = row[j];
                        v += m * c_val[j];
                        if need_grad {
                            vx += m * c_gx[j];
                            vy += m * c_gy[j];
                            vz += m * c_gz[j];
                        }
                    }
                    phi_out[i] = v;
                    if need_grad {
                        gx_out[i] = vx;
                        gy_out[i] = vy;
                        gz_out[i] = vz;
                    }
                }
            } else {
                phi_out.copy_from_slice(&c_val);
                if need_grad {
                    gx_out.copy_from_slice(&c_gx);
                    gy_out.copy_from_slice(&c_gy);
                    gz_out.copy_from_slice(&c_gz);
                }
            }
            return;
        }
        _ => {}
    }

    let nc = shell.nc;
    let mut c_val_buf = [0.0_f64; 28];
    let mut c_gx_buf = [0.0_f64; 28];
    let mut c_gy_buf = [0.0_f64; 28];
    let mut c_gz_buf = [0.0_f64; 28];
    let mut heap_buf = if nc > 28 {
        vec![0.0_f64; 4 * nc]
    } else {
        Vec::new()
    };
    let (c_val, c_gx, c_gy, c_gz): (&mut [f64], &mut [f64], &mut [f64], &mut [f64]) = if nc <= 28 {
        (
            &mut c_val_buf[..nc],
            &mut c_gx_buf[..nc],
            &mut c_gy_buf[..nc],
            &mut c_gz_buf[..nc],
        )
    } else {
        let (a, rest) = heap_buf.split_at_mut(nc);
        let (b, rest) = rest.split_at_mut(nc);
        let (c, d) = rest.split_at_mut(nc);
        (a, b, c, d)
    };
    for prim in &shell.prims {
        let exp_val = (-prim.exp * r2).exp();
        if exp_val < 1.0e-18 {
            continue;
        }
        for (ic, &[lx, ly, lz]) in shell.tuples.iter().enumerate() {
            let w = prim.coeff_norm[ic] * exp_val;
            let px = dx.powi(i32::from(lx));
            let py = dy.powi(i32::from(ly));
            let pz = dz.powi(i32::from(lz));
            c_val[ic] += w * px * py * pz;
            if need_grad {
                let dpx = if lx > 0 {
                    f64::from(lx) * dx.powi(i32::from(lx - 1))
                } else {
                    0.0
                } - prim.two_exp * dx * px;
                let dpy = if ly > 0 {
                    f64::from(ly) * dy.powi(i32::from(ly - 1))
                } else {
                    0.0
                } - prim.two_exp * dy * py;
                let dpz = if lz > 0 {
                    f64::from(lz) * dz.powi(i32::from(lz - 1))
                } else {
                    0.0
                } - prim.two_exp * dz * pz;
                c_gx[ic] += w * dpx * py * pz;
                c_gy[ic] += w * px * dpy * pz;
                c_gz[ic] += w * px * py * dpz;
            }
        }
    }
    if let Some((n_sph, _, mat)) = sph {
        for i in 0..*n_sph {
            let mut v = 0.0;
            let mut vx = 0.0;
            let mut vy = 0.0;
            let mut vz = 0.0;
            for j in 0..nc {
                let m = mat[i * nc + j];
                v += m * c_val[j];
                if need_grad {
                    vx += m * c_gx[j];
                    vy += m * c_gy[j];
                    vz += m * c_gz[j];
                }
            }
            phi_out[i] = v;
            if need_grad {
                gx_out[i] = vx;
                gy_out[i] = vy;
                gz_out[i] = vz;
            }
        }
    } else {
        phi_out.copy_from_slice(c_val);
        if need_grad {
            gx_out.copy_from_slice(c_gx);
            gy_out.copy_from_slice(c_gy);
            gz_out.copy_from_slice(c_gz);
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_active_ao_and_grad(
    r: [f64; 3],
    basis: &BasisSet,
    sph_mats: &[Option<(usize, usize, Vec<f64>)>],
    active_shells: &[usize],
    need_grad: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
) {
    let mut off = 0_usize;
    for &s_idx in active_shells {
        let shell = &basis.shells[s_idx];
        let nf = shell.n_functions();
        eval_shell_and_grad(
            r,
            shell,
            sph_mats[s_idx].as_ref(),
            need_grad,
            &mut phi_out[off..off + nf],
            if need_grad {
                &mut gx_out[off..off + nf]
            } else {
                &mut []
            },
            if need_grad {
                &mut gy_out[off..off + nf]
            } else {
                &mut []
            },
            if need_grad {
                &mut gz_out[off..off + nf]
            } else {
                &mut []
            },
        );
        off += nf;
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn eval_shell_and_grad(
    r: [f64; 3],
    shell: &ContractedShell,
    sph: Option<&(usize, usize, Vec<f64>)>,
    need_grad: bool,
    phi_out: &mut [f64],
    gx_out: &mut [f64],
    gy_out: &mut [f64],
    gz_out: &mut [f64],
) {
    let dx = r[0] - shell.center_bohr.0[0];
    let dy = r[1] - shell.center_bohr.0[1];
    let dz = r[2] - shell.center_bohr.0[2];
    let r2 = dx * dx + dy * dy + dz * dz;

    let tuples = cartesian_tuples(shell.angular_momentum.0);
    let nc = tuples.len();
    let mut c_val_buf = [0.0_f64; 28];
    let mut c_gx_buf = [0.0_f64; 28];
    let mut c_gy_buf = [0.0_f64; 28];
    let mut c_gz_buf = [0.0_f64; 28];
    let mut heap_buf = if nc > 28 {
        vec![0.0_f64; 4 * nc]
    } else {
        Vec::new()
    };
    let (c_val, c_gx, c_gy, c_gz): (&mut [f64], &mut [f64], &mut [f64], &mut [f64]) = if nc <= 28 {
        (
            &mut c_val_buf[..nc],
            &mut c_gx_buf[..nc],
            &mut c_gy_buf[..nc],
            &mut c_gz_buf[..nc],
        )
    } else {
        let (a, rest) = heap_buf.split_at_mut(nc);
        let (b, rest) = rest.split_at_mut(nc);
        let (c, d) = rest.split_at_mut(nc);
        (a, b, c, d)
    };

    for prim in &shell.primitives {
        let exp_val = (-prim.exponent * r2).exp();
        if exp_val < 1.0e-18 {
            continue;
        }
        let rad = prim.coefficient * exp_val;
        let two_a = 2.0 * prim.exponent;
        for (ic, &[lx, ly, lz]) in tuples.iter().enumerate() {
            let norm = cartesian_normalization(prim.exponent, lx, ly, lz);
            let w = rad * norm;
            let px = dx.powi(i32::from(lx));
            let py = dy.powi(i32::from(ly));
            let pz = dz.powi(i32::from(lz));
            c_val[ic] += w * px * py * pz;

            if need_grad {
                let dpx = if lx > 0 {
                    f64::from(lx) * dx.powi(i32::from(lx - 1))
                } else {
                    0.0
                } - two_a * dx * px;
                let dpy = if ly > 0 {
                    f64::from(ly) * dy.powi(i32::from(ly - 1))
                } else {
                    0.0
                } - two_a * dy * py;
                let dpz = if lz > 0 {
                    f64::from(lz) * dz.powi(i32::from(lz - 1))
                } else {
                    0.0
                } - two_a * dz * pz;
                c_gx[ic] += w * dpx * py * pz;
                c_gy[ic] += w * px * dpy * pz;
                c_gz[ic] += w * px * py * dpz;
            }
        }
    }

    if let Some((n_sph, _, mat)) = sph {
        for i in 0..*n_sph {
            let mut v = 0.0;
            let mut vx = 0.0;
            let mut vy = 0.0;
            let mut vz = 0.0;
            for j in 0..nc {
                let m = mat[i * nc + j];
                v += m * c_val[j];
                if need_grad {
                    vx += m * c_gx[j];
                    vy += m * c_gy[j];
                    vz += m * c_gz[j];
                }
            }
            phi_out[i] = v;
            if need_grad {
                gx_out[i] = vx;
                gy_out[i] = vy;
                gz_out[i] = vz;
            }
        }
    } else {
        phi_out.copy_from_slice(c_val);
        if need_grad {
            gx_out.copy_from_slice(c_gx);
            gy_out.copy_from_slice(c_gy);
            gz_out.copy_from_slice(c_gz);
        }
    }
}

pub(crate) fn precompute_sph_mats(basis: &BasisSet) -> Vec<Option<(usize, usize, Vec<f64>)>> {
    basis
        .shells
        .iter()
        .map(|s| {
            if s.is_spherical && s.angular_momentum.0 >= 2 {
                Some(cartesian_to_spherical_matrix(s.angular_momentum.0).expect("valid L"))
            } else {
                None
            }
        })
        .collect()
}

fn solve_one(
    f: &Matrix64,
    x: &Matrix64,
    backend: &dyn ComputeBackend,
) -> Result<(Vec<f64>, Matrix64)> {
    let fo = backend.matmul(&x.transpose(), f)?.matmul(x)?;
    let eig = backend.symmetric_eigh(&fo)?;
    let c = backend.matmul(x, &eig.eigenvectors)?;
    Ok((eig.eigenvalues, c))
}

fn build_closed_density(
    mo: &Matrix64,
    n_occ: usize,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    let mut d = build_occ_dens(mo, n_occ, backend)?;
    for r in 0..d.nrows() {
        for c in 0..d.ncols() {
            d.set(r, c, 2.0 * d.get(r, c));
        }
    }
    Ok(d)
}

fn build_occ_dens(mo: &Matrix64, n_occ: usize, backend: &dyn ComputeBackend) -> Result<Matrix64> {
    let n = mo.nrows();
    if n_occ == 0 {
        return Ok(Matrix64::zeros(n, n));
    }
    let mut co = Matrix64::zeros(n, n_occ);
    for r in 0..n {
        for c in 0..n_occ {
            co.set(r, c, mo.get(r, c));
        }
    }
    backend.matmul(&co, &co.transpose())
}

fn sub_mats(a: &Matrix64, b: &Matrix64) -> Matrix64 {
    let mut out = Matrix64::zeros(a.nrows(), a.ncols());
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            out.set(r, c, a.get(r, c) - b.get(r, c));
        }
    }
    out
}

fn scale_mat(a: &Matrix64, f: f64) -> Matrix64 {
    let mut out = Matrix64::zeros(a.nrows(), a.ncols());
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            out.set(r, c, f * a.get(r, c));
        }
    }
    out
}

fn stack_vert(top: &Matrix64, bot: &Matrix64) -> Matrix64 {
    let (n, m) = (top.nrows(), top.ncols());
    let mut out = Matrix64::zeros(2 * n, m);
    for r in 0..n {
        for c in 0..m {
            out.set(r, c, top.get(r, c));
            out.set(n + r, c, bot.get(r, c));
        }
    }
    out
}

fn split_vert(st: &Matrix64, n: usize) -> (Matrix64, Matrix64) {
    let m = st.ncols();
    let (mut top, mut bot) = (Matrix64::zeros(n, m), Matrix64::zeros(n, m));
    for r in 0..n {
        for c in 0..m {
            top.set(r, c, st.get(r, c));
            bot.set(r, c, st.get(n + r, c));
        }
    }
    (top, bot)
}

fn rms_diff(a: &Matrix64, b: &Matrix64) -> f64 {
    let mut acc = 0.0;
    for r in 0..a.nrows() {
        for c in 0..a.ncols() {
            let d = a.get(r, c) - b.get(r, c);
            acc += d * d;
        }
    }
    (acc / (a.nrows() * a.ncols()) as f64).sqrt()
}

/// Per-point XC grid quantities exported from a converged DFT calculation (read-only).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DftXcGridExport {
    pub functional: String,
    pub spin_kind: SpinKind,
    pub n_points: usize,
    pub xc_energy_ha: f64,
    pub nuclear_repulsion_ha: f64,
    pub total_energy_ha: f64,
    pub weights: Vec<f64>,
    pub rho_a: Vec<f64>,
    pub rho_b: Vec<f64>,
    pub gamma_aa: Vec<f64>,
    pub gamma_ab: Vec<f64>,
    pub gamma_bb: Vec<f64>,
    pub tau_a: Vec<f64>,
    pub tau_b: Vec<f64>,
    pub e_xc: Vec<f64>,
}

/// Evaluate and return per-point `(rho, gamma, tau, weight, e_xc)` on the DFT grid from a converged `DftResult`.
pub fn export_dft_xc_grid_samples(
    molecule: &Molecule,
    basis: &BasisSet,
    dft: &DftResult,
    grid_level: GridLevel,
    backend: &dyn ComputeBackend,
) -> Result<DftXcGridExport> {
    let n = basis.n_basis();
    let need_grad = dft.functional.is_gga();
    let is_meta = dft.functional.is_meta_gga();
    let grid = MolecularGrid::build(molecule, grid_level);
    let sph_mats = precompute_sph_mats(basis);
    let pre = PrecomputedGridAo::build(basis, &sph_mats, &grid.points, need_grad, 0.0, None)?;

    let polarized = dft.beta_density_matrix.is_some();
    let (da, db) = if let Some(ref b_vec) = dft.beta_density_matrix {
        (
            Matrix64::from_row_major(n, n, &dft.alpha_density_matrix)?,
            Matrix64::from_row_major(n, n, b_vec)?,
        )
    } else {
        let p_tot = Matrix64::from_row_major(n, n, &dft.alpha_density_matrix)?;
        let half = scale_mat(&p_tot, 0.5);
        (half.clone(), half)
    };

    let mut weights = Vec::new();
    let mut rho_a = Vec::new();
    let mut rho_b = Vec::new();
    let mut gamma_aa = Vec::new();
    let mut gamma_ab = Vec::new();
    let mut gamma_bb = Vec::new();
    let mut tau_a = Vec::new();
    let mut tau_b = Vec::new();
    let mut e_xc = Vec::new();

    for storage in &pre.batches {
        let GridBatchStorage::Cached(batch) = storage else {
            continue;
        };
        let p = batch.weights.len();
        let m = batch.active_aos.len();
        let phi_mat = Matrix64::from_row_major(p, m, &batch.phi)?;
        let gx_mat = batch
            .gx
            .as_ref()
            .map(|v| Matrix64::from_row_major(p, m, v))
            .transpose()?;
        let gy_mat = batch
            .gy
            .as_ref()
            .map(|v| Matrix64::from_row_major(p, m, v))
            .transpose()?;
        let gz_mat = batch
            .gz
            .as_ref()
            .map(|v| Matrix64::from_row_major(p, m, v))
            .transpose()?;
        let t_a = backend.matmul(&phi_mat, &da)?;
        let ra_vec = backend.row_dot(&phi_mat, &t_a)?;
        let (gax_vec, gay_vec, gaz_vec, tau_a_vec) = if need_grad {
            if let (Some(gx), Some(gy), Some(gz)) = (&gx_mat, &gy_mat, &gz_mat) {
                let rx = backend.row_dot(gx, &t_a)?;
                let ry = backend.row_dot(gy, &t_a)?;
                let rz = backend.row_dot(gz, &t_a)?;
                let ta_vec = if is_meta {
                    let uax = backend.matmul(gx, &da)?;
                    let uay = backend.matmul(gy, &da)?;
                    let uaz = backend.matmul(gz, &da)?;
                    let txx = backend.row_dot(gx, &uax)?;
                    let tyy = backend.row_dot(gy, &uay)?;
                    let tzz = backend.row_dot(gz, &uaz)?;
                    (0..p).map(|g| 0.5 * (txx[g] + tyy[g] + tzz[g])).collect()
                } else {
                    vec![0.0; p]
                };
                (rx, ry, rz, ta_vec)
            } else {
                (vec![0.0; p], vec![0.0; p], vec![0.0; p], vec![0.0; p])
            }
        } else {
            (vec![0.0; p], vec![0.0; p], vec![0.0; p], vec![0.0; p])
        };

        let (rb_vec, gbx_vec, gby_vec, gbz_vec, tau_b_vec) = if polarized {
            let t_b = backend.matmul(&phi_mat, &db)?;
            let rb = backend.row_dot(&phi_mat, &t_b)?;
            if need_grad {
                if let (Some(gx), Some(gy), Some(gz)) = (&gx_mat, &gy_mat, &gz_mat) {
                    let rx = backend.row_dot(gx, &t_b)?;
                    let ry = backend.row_dot(gy, &t_b)?;
                    let rz = backend.row_dot(gz, &t_b)?;
                    let tb_vec = if is_meta {
                        let ubx = backend.matmul(gx, &db)?;
                        let uby = backend.matmul(gy, &db)?;
                        let ubz = backend.matmul(gz, &db)?;
                        let txx = backend.row_dot(gx, &ubx)?;
                        let tyy = backend.row_dot(gy, &uby)?;
                        let tzz = backend.row_dot(gz, &ubz)?;
                        (0..p).map(|g| 0.5 * (txx[g] + tyy[g] + tzz[g])).collect()
                    } else {
                        vec![0.0; p]
                    };
                    (rb, rx, ry, rz, tb_vec)
                } else {
                    (rb, vec![0.0; p], vec![0.0; p], vec![0.0; p], vec![0.0; p])
                }
            } else {
                (rb, vec![0.0; p], vec![0.0; p], vec![0.0; p], vec![0.0; p])
            }
        } else {
            (
                ra_vec.clone(),
                gax_vec.clone(),
                gay_vec.clone(),
                gaz_vec.clone(),
                tau_a_vec.clone(),
            )
        };

        for g in 0..p {
            let w = batch.weights[g];
            let ra = ra_vec[g];
            let rb = rb_vec[g];
            let (gaa, gab, gbb) = if need_grad {
                let ga = [2.0 * gax_vec[g], 2.0 * gay_vec[g], 2.0 * gaz_vec[g]];
                let gb = [2.0 * gbx_vec[g], 2.0 * gby_vec[g], 2.0 * gbz_vec[g]];
                (
                    ga[0] * ga[0] + ga[1] * ga[1] + ga[2] * ga[2],
                    ga[0] * gb[0] + ga[1] * gb[1] + ga[2] * gb[2],
                    gb[0] * gb[0] + gb[1] * gb[1] + gb[2] * gb[2],
                )
            } else {
                (0.0, 0.0, 0.0)
            };
            let ta = if is_meta { tau_a_vec[g] } else { 0.0 };
            let tb = if is_meta { tau_b_vec[g] } else { 0.0 };
            let xc = if ra + rb < 1.0e-18 {
                0.0
            } else {
                evaluate_xc_point_meta(dft.functional, ra, rb, gaa, gab, gbb, ta, tb).e_xc
            };
            weights.push(w);
            rho_a.push(ra);
            rho_b.push(rb);
            gamma_aa.push(gaa);
            gamma_ab.push(gab);
            gamma_bb.push(gbb);
            tau_a.push(ta);
            tau_b.push(tb);
            e_xc.push(xc);
        }
    }

    Ok(DftXcGridExport {
        functional: dft.functional.name().to_string(),
        spin_kind: dft.spin_kind,
        n_points: weights.len(),
        xc_energy_ha: dft.xc_energy_ha,
        nuclear_repulsion_ha: dft.nuclear_repulsion_ha,
        total_energy_ha: dft.total_energy_ha,
        weights,
        rho_a,
        rho_b,
        gamma_aa,
        gamma_ab,
        gamma_bb,
        tau_a,
        tau_b,
        e_xc,
    })
}

fn to_row_major(m: &Matrix64) -> Vec<f64> {
    let mut out = Vec::with_capacity(m.nrows() * m.ncols());
    for r in 0..m.nrows() {
        for c in 0..m.ncols() {
            out.push(m.get(r, c));
        }
    }
    out
}

#[cfg(test)]
mod step_h_tests {
    use super::*;
    use molecule_model::Atom;
    use quantum_types::{Charge, Element, SpinMultiplicity};

    fn mol_from_angstrom(atoms: &[(&str, f64, f64, f64)]) -> Molecule {
        let mut out = Vec::with_capacity(atoms.len());
        for &(sym, x, y, z) in atoms {
            let el = Element::from_symbol(sym).expect("valid element");
            out.push(Atom::from_angstrom(el, [x, y, z]));
        }
        Molecule::new("test", out, Charge(0), SpinMultiplicity(1)).expect("valid mol")
    }

    #[test]
    fn xc_screening_matches_unscreened_and_recompute_fallback() {
        let backend = compute_backend::CpuReferenceBackend::detect();
        let water = mol_from_angstrom(&[
            ("O", 0.0, 0.0, 0.1173),
            ("H", 0.0, 0.7572, -0.4692),
            ("H", 0.0, -0.7572, -0.4692),
        ]);
        let benzene = mol_from_angstrom(&[
            ("C", 0.000000, 1.396200, 0.0),
            ("C", 1.209145, 0.698100, 0.0),
            ("C", 1.209145, -0.698100, 0.0),
            ("C", 0.000000, -1.396200, 0.0),
            ("C", -1.209145, -0.698100, 0.0),
            ("C", -1.209145, 0.698100, 0.0),
            ("H", 0.000000, 2.479200, 0.0),
            ("H", 2.147050, 1.239600, 0.0),
            ("H", 2.147050, -1.239600, 0.0),
            ("H", 0.000000, -2.479200, 0.0),
            ("H", -2.147050, -1.239600, 0.0),
            ("H", -2.147050, 1.239600, 0.0),
        ]);
        let glycine = mol_from_angstrom(&[
            ("H", 0.1622, -1.0628, 1.5533),
            ("C", 0.3567, -0.0905, 1.0501),
            ("H", -0.0181, 0.6975, 1.7355),
            ("N", 1.7875, 0.1811, 0.7976),
            ("H", 2.2858, 0.1158, 1.6592),
            ("H", 2.1579, -0.4801, 0.1480),
            ("C", -0.4086, -0.0874, -0.2553),
            ("O", -0.1765, -0.7075, -1.2773),
            ("O", -1.5162, 0.6883, -0.2681),
            ("H", -1.9411, 0.6382, -1.1188),
        ]);

        for (label, mol) in [
            ("water", &water),
            ("benzene", &benzene),
            ("glycine", &glycine),
        ] {
            let basis = basis_sets::load_builtin_basis("6-31G(d)", mol, None).expect("basis");
            let cfg_screened = DftConfig {
                functional: XcFunctional::B3lyp,
                grid: GridLevel::Fine,
                ao_screen_threshold: Some(1.0e-12),
                eri_cache_budget_bytes: Some(256 * 1024 * 1024),
                ..Default::default()
            };
            let cfg_unscreened = DftConfig {
                ao_screen_threshold: Some(0.0),
                ..cfg_screened.clone()
            };
            let r_scr =
                run_rks(mol, &basis, &backend, &cfg_screened, None, |_| {}).expect("screened");
            let r_unscr =
                run_rks(mol, &basis, &backend, &cfg_unscreened, None, |_| {}).expect("unscreened");
            let de = (r_scr.total_energy_ha - r_unscr.total_energy_ha).abs();
            assert!(
                de <= 1.0e-9,
                "{label}: screened vs unscreened |dE| = {de:.3e} > 1e-9"
            );

            let grid = MolecularGrid::build(mol, GridLevel::Fine);
            let p_half = scale_mat(
                &Matrix64::from_row_major(
                    r_scr.n_basis,
                    r_scr.n_basis,
                    &r_scr.alpha_density_matrix,
                )
                .unwrap(),
                0.5,
            );
            let g_scr = crate::grad::xc_gradient_contraction_with_threshold(
                mol,
                &basis,
                &grid,
                XcFunctional::B3lyp,
                &p_half,
                None,
                1.0e-12,
            );
            let g_unscr = crate::grad::xc_gradient_contraction_with_threshold(
                mol,
                &basis,
                &grid,
                XcFunctional::B3lyp,
                &p_half,
                None,
                0.0,
            );
            let max_dg = g_scr
                .iter()
                .flatten()
                .zip(g_unscr.iter().flatten())
                .map(|(a, b)| (a - b).abs())
                .fold(0.0_f64, f64::max);
            assert!(
                max_dg <= 1.0e-7,
                "{label}: screened vs unscreened XC gradient max |dG| = {max_dg:.3e} > 1e-7"
            );
        }

        // Forced low-budget AO cache test (water): proves recompute path matches cached within 1e-9 Eh
        let basis_w = basis_sets::load_builtin_basis("6-31G(d)", &water, None).expect("basis");
        let cfg_cached = DftConfig {
            functional: XcFunctional::B3lyp,
            grid: GridLevel::Fine,
            ..Default::default()
        };
        let cfg_recompute = DftConfig {
            ao_cache_budget_bytes: Some(1),
            ..cfg_cached.clone()
        };
        let r_c = run_rks(&water, &basis_w, &backend, &cfg_cached, None, |_| {}).expect("cached");
        let r_r =
            run_rks(&water, &basis_w, &backend, &cfg_recompute, None, |_| {}).expect("recompute");
        assert!(
            r_r.ao_cache_note.contains("recomputing"),
            "expected recomputing note, got: {}",
            r_r.ao_cache_note
        );
        let de = (r_c.total_energy_ha - r_r.total_energy_ha).abs();
        assert!(de <= 1.0e-9, "recompute vs cached |dE| = {de:.3e} > 1e-9");
    }

    #[test]
    fn step_y_ao_kernel_parity_and_cache_log_lines() {
        let water = mol_from_angstrom(&[
            ("O", 0.0, 0.0, 0.1173),
            ("H", 0.0, 0.7572, -0.4692),
            ("H", 0.0, -0.7572, -0.4692),
        ]);
        let benzene = mol_from_angstrom(&[
            ("C", 0.000000, 1.396200, 0.0),
            ("C", 1.209145, 0.698100, 0.0),
            ("C", 1.209145, -0.698100, 0.0),
            ("C", 0.000000, -1.396200, 0.0),
            ("C", -1.209145, -0.698100, 0.0),
            ("C", -1.209145, 0.698100, 0.0),
            ("H", 0.000000, 2.479200, 0.0),
            ("H", 2.147050, 1.239600, 0.0),
            ("H", 2.147050, -1.239600, 0.0),
            ("H", 0.000000, -2.479200, 0.0),
            ("H", -2.147050, -1.239600, 0.0),
            ("H", -2.147050, 1.239600, 0.0),
        ]);
        let glycine = mol_from_angstrom(&[
            ("H", 0.1622, -1.0628, 1.5533),
            ("C", 0.3567, -0.0905, 1.0501),
            ("H", -0.0181, 0.6975, 1.7355),
            ("N", 1.7875, 0.1811, 0.7976),
            ("H", 2.2858, 0.1158, 1.6592),
            ("H", 2.1579, -0.4801, 0.1480),
            ("C", -0.4086, -0.0874, -0.2553),
            ("O", -0.1765, -0.7075, -1.2773),
            ("O", -1.5162, 0.6883, -0.2681),
            ("H", -1.9411, 0.6382, -1.1188),
        ]);
        let ch3 = Molecule::new(
            "ch3",
            vec![
                Atom::from_angstrom(Element::from_symbol("C").unwrap(), [0.0, 0.0, 0.0]),
                Atom::from_angstrom(Element::from_symbol("H").unwrap(), [1.079, 0.0, 0.0]),
                Atom::from_angstrom(Element::from_symbol("H").unwrap(), [-0.5395, 0.9344, 0.0]),
                Atom::from_angstrom(Element::from_symbol("H").unwrap(), [-0.5395, -0.9344, 0.0]),
            ],
            Charge(0),
            SpinMultiplicity(2),
        )
        .unwrap();
        let co = mol_from_angstrom(&[("C", 0.0, 0.0, 0.0), ("O", 0.0, 0.0, 1.128)]);

        let pts = [
            [0.1, -0.2, 0.3],
            [0.8, 0.5, -0.4],
            [-1.3, 0.9, 1.1],
            [2.2, -1.7, 0.6],
            [0.0, 0.0, 4.5],
        ];
        for (label, mol, bname) in [
            ("water", &water, "6-31G(d)"),
            ("benzene", &benzene, "6-31G(d)"),
            ("glycine", &glycine, "6-31G(d)"),
            ("ch3", &ch3, "6-31G(d)"),
            ("co_def2svp", &co, "def2-SVP"),
        ] {
            let basis = basis_sets::load_builtin_basis(bname, mol, None).expect("basis");
            let sph_mats = precompute_sph_mats(&basis);
            let precomp: Vec<PrecompShell> =
                basis.shells.iter().map(PrecompShell::from_shell).collect();
            let active_shells: Vec<usize> = (0..basis.shells.len()).collect();
            let n = basis.n_basis();
            let mut phi_ref = vec![0.0; n];
            let mut gx_ref = vec![0.0; n];
            let mut gy_ref = vec![0.0; n];
            let mut gz_ref = vec![0.0; n];
            let mut phi_new = vec![0.0; n];
            let mut gx_new = vec![0.0; n];
            let mut gy_new = vec![0.0; n];
            let mut gz_new = vec![0.0; n];
            for &pt in &pts {
                eval_active_ao_and_grad(
                    pt,
                    &basis,
                    &sph_mats,
                    &active_shells,
                    true,
                    &mut phi_ref,
                    &mut gx_ref,
                    &mut gy_ref,
                    &mut gz_ref,
                );
                eval_active_ao_and_grad_fast(
                    pt,
                    &precomp,
                    &sph_mats,
                    &active_shells,
                    true,
                    &mut phi_new,
                    &mut gx_new,
                    &mut gy_new,
                    &mut gz_new,
                );
                for (tag, a, b) in [
                    ("phi", &phi_new, &phi_ref),
                    ("gx", &gx_new, &gx_ref),
                    ("gy", &gy_new, &gy_ref),
                    ("gz", &gz_new, &gz_ref),
                ] {
                    for (&vn, &vr) in a.iter().zip(b.iter()) {
                        let scale = vr.abs().max(1.0);
                        let rel = (vn - vr).abs() / scale;
                        assert!(
                            rel <= 1.0e-14,
                            "{label} {tag} pt={pt:?} rel diff {rel:.3e} > 1e-14 (new={vn}, ref={vr})"
                        );
                    }
                }
            }
        }

        // Verify AO & ERI cache decision log lines and JSON fields
        quantum_types::stage_timers::reset();
        quantum_types::stage_timers::record_eri_cache(1024, 5000);
        quantum_types::stage_timers::record_eri_cache_decision(1024, 4096);
        quantum_types::stage_timers::record_ao_cache_decision(3, 4, 8000, 6000);
        let snap = quantum_types::stage_timers::snapshot(100_000);
        assert!(snap.counters.eri_cache_used);
        assert_eq!(snap.counters.eri_cache_needed_bytes, 1024);
        assert_eq!(snap.counters.eri_cache_budget_bytes, 4096);
        assert!(!snap.counters.ao_cache_used);
        assert_eq!(snap.counters.ao_cache_cached_batches, 3);
        assert_eq!(snap.counters.ao_cache_total_batches, 4);
        let txt = quantum_types::stage_timers::format_stage_timings_lines(&snap).join("\n");
        assert!(
            txt.contains("ERI cache: used=true"),
            "missing ERI cache log line: {txt}"
        );
        assert!(
            txt.contains("AO cache: used=false (3/4 batches)"),
            "missing AO cache log line: {txt}"
        );
    }

    #[test]
    fn direct_incremental_b3lyp_matches_cached_within_1e9() {
        let backend = compute_backend::CpuReferenceBackend::detect();
        let water = mol_from_angstrom(&[
            ("O", 0.0, 0.0, 0.117297),
            ("H", 0.0, 0.757200, -0.469169),
            ("H", 0.0, -0.757200, -0.469169),
        ]);
        let benzene = mol_from_angstrom(&[
            ("C", 0.0, 1.396, 0.0),
            ("C", 1.208971, 0.698, 0.0),
            ("C", 1.208971, -0.698, 0.0),
            ("C", 0.0, -1.396, 0.0),
            ("C", -1.208971, -0.698, 0.0),
            ("C", -1.208971, 0.698, 0.0),
            ("H", 0.0, 2.482, 0.0),
            ("H", 2.149475, 1.241, 0.0),
            ("H", 2.149475, -1.241, 0.0),
            ("H", 0.0, -2.482, 0.0),
            ("H", -2.149475, -1.241, 0.0),
            ("H", -2.149475, 1.241, 0.0),
        ]);
        let glycine = mol_from_angstrom(&[
            ("H", 0.1622, -1.0628, 1.5533),
            ("C", 0.3567, -0.0905, 1.0501),
            ("H", -0.0181, 0.6975, 1.7355),
            ("N", 1.7875, 0.1811, 0.7976),
            ("H", 2.2858, 0.1158, 1.6592),
            ("H", 2.1579, -0.4801, 0.1480),
            ("C", -0.4086, -0.0874, -0.2553),
            ("O", -0.1765, -0.7075, -1.2773),
            ("O", -1.5162, 0.6883, -0.2681),
            ("H", -1.9411, 0.6382, -1.1188),
        ]);
        for (label, mol) in [
            ("water", &water),
            ("benzene", &benzene),
            ("glycine", &glycine),
        ] {
            let basis = basis_sets::load_builtin_basis("6-31G(d)", mol, None).expect("basis");
            let cfg_c = DftConfig {
                functional: XcFunctional::B3lyp,
                grid: GridLevel::Fine,
                energy_tol: 1.0e-10,
                density_rms_tol: 1.0e-9,
                require_density_rms: true,
                eri_cache_budget_bytes: Some(256 * 1024 * 1024),
                ..Default::default()
            };
            let cfg_d = DftConfig {
                eri_cache_budget_bytes: None,
                ..cfg_c.clone()
            };
            let rc = run_rks(mol, &basis, &backend, &cfg_c, None, |_| {}).expect("cached");
            let rd = run_rks(mol, &basis, &backend, &cfg_d, None, |_| {}).expect("direct");
            let de = (rc.total_energy_ha - rd.total_energy_ha).abs();
            assert!(
                de < 1.0e-9,
                "{label}: direct incremental vs cached |dE| = {de:.3e} > 1e-9"
            );
        }
        // CH3 UKS
        let ch3 = Molecule {
            name: "ch3".into(),
            atoms: vec![
                Atom {
                    element: Element::from_atomic_number(6).unwrap(),
                    position_bohr: quantum_types::Bohr3([0.0, 0.0, 0.0]),
                    mass_amu: 12.0,
                    nuclear_charge: 6.0,
                    frozen: false,
                },
                Atom {
                    element: Element::from_atomic_number(1).unwrap(),
                    position_bohr: quantum_types::Bohr3([2.039, 0.0, 0.0]),
                    mass_amu: 1.007825,
                    nuclear_charge: 1.0,
                    frozen: false,
                },
                Atom {
                    element: Element::from_atomic_number(1).unwrap(),
                    position_bohr: quantum_types::Bohr3([-1.0195, 1.7658, 0.0]),
                    mass_amu: 1.007825,
                    nuclear_charge: 1.0,
                    frozen: false,
                },
                Atom {
                    element: Element::from_atomic_number(1).unwrap(),
                    position_bohr: quantum_types::Bohr3([-1.0195, -1.7658, 0.0]),
                    mass_amu: 1.007825,
                    nuclear_charge: 1.0,
                    frozen: false,
                },
            ],
            charge: quantum_types::Charge(0),
            multiplicity: quantum_types::SpinMultiplicity(2),
        };
        let b_ch3 = basis_sets::load_builtin_basis("6-31G(d)", &ch3, None).expect("basis");
        let cfg_c = DftConfig {
            functional: XcFunctional::B3lyp,
            grid: GridLevel::Fine,
            energy_tol: 1.0e-10,
            density_rms_tol: 1.0e-9,
            require_density_rms: true,
            eri_cache_budget_bytes: Some(256 * 1024 * 1024),
            ..Default::default()
        };
        let cfg_d = DftConfig {
            eri_cache_budget_bytes: None,
            ..cfg_c.clone()
        };
        let uc = run_uks(&ch3, &b_ch3, &backend, &cfg_c, None, |_| {}).expect("uks cached");
        let ud = run_uks(&ch3, &b_ch3, &backend, &cfg_d, None, |_| {}).expect("uks direct");
        let de = (uc.total_energy_ha - ud.total_energy_ha).abs();
        assert!(
            de < 1.0e-9,
            "ch3 UKS: direct incremental vs cached |dE| = {de:.3e} > 1e-9"
        );
    }
}
