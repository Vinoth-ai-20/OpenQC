//! Restricted Open-Shell Hartree-Fock (ROHF) using Guest-Saunders / Roothaan effective Fock
//! and Pulay DIIS extrapolation.

use std::sync::atomic::{AtomicBool, Ordering};

use basis_sets::BasisSet;
use compute_backend::ComputeBackend;
use linear_algebra::{DEFAULT_OVERLAP_THRESHOLD, Matrix64};
use molecular_integrals::{
    OneElectronIntegrals, SchwarzMatrix, build_jk_direct, compute_one_electron_integrals,
};
use molecule_model::Molecule;
use quantum_types::constants::AU_TO_DEBYE;
use quantum_types::{EngineError, ExternalPotential, Result, SpinKind};
use serde::{Deserialize, Serialize};

use crate::diis::DiisExtrapolator;
use crate::sad::build_sad_density;
use crate::{
    InitialGuess, ScfCycleRecord, add_matrices, matrix_to_row_major, rms_difference, sub_matrices,
};

/// Configuration for Restricted Open-Shell Hartree-Fock (ROHF).
fn default_true_rohf() -> bool {
    true
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RohfConfig {
    pub max_cycles: usize,
    pub energy_tol: f64,
    pub density_rms_tol: f64,
    #[serde(default = "default_true_rohf")]
    pub require_density_rms: bool,
    #[serde(default)]
    pub commutator_tol: Option<f64>,
    pub eri_threshold: f64,
    pub overlap_threshold: f64,
    pub diis_subspace: usize,
    pub guess: InitialGuess,
    /// Optional memory budget in bytes for the in-core ERI cache (`None` forces direct J/K).
    #[serde(default)]
    pub eri_cache_budget_bytes: Option<u64>,
}

impl Default for RohfConfig {
    fn default() -> Self {
        Self {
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
        }
    }
}

/// Converged Restricted Open-Shell Hartree-Fock result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RohfResult {
    pub spin_kind: SpinKind,
    pub n_electrons: usize,
    pub n_alpha: usize,
    pub n_beta: usize,
    pub n_basis: usize,
    pub n_independent: usize,
    pub nuclear_repulsion_ha: f64,
    pub electronic_energy_ha: f64,
    pub total_energy_ha: f64,
    pub kinetic_energy_ha: f64,
    pub s_squared_exact: f64,
    pub s_squared_expectation: f64,
    pub converged: bool,
    pub cycles: Vec<ScfCycleRecord>,
    pub orbital_energies_ha: Vec<f64>,
    pub mo_coefficients: Vec<f64>,
    pub alpha_density_matrix: Vec<f64>,
    pub beta_density_matrix: Vec<f64>,
    pub mulliken_charges: Vec<f64>,
    pub mulliken_spin_densities: Vec<f64>,
    pub dipole_au: [f64; 3],
    pub dipole_debye: f64,
}

/// Execute a Restricted Open-Shell Hartree-Fock (ROHF) SCF calculation.
pub fn run_rohf<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &RohfConfig,
    cancel: Option<&AtomicBool>,
    on_cycle: F,
) -> Result<RohfResult>
where
    F: FnMut(&ScfCycleRecord),
{
    run_rohf_with_ext(molecule, basis, backend, config, None, cancel, on_cycle)
}

/// Execute ROHF SCF with an optional external density-dependent potential (e.g., PCM).
pub fn run_rohf_with_ext<F>(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
    config: &RohfConfig,
    ext_pot: Option<&dyn ExternalPotential>,
    cancel: Option<&AtomicBool>,
    mut on_cycle: F,
) -> Result<RohfResult>
where
    F: FnMut(&ScfCycleRecord),
{
    molecule.validate()?;
    let (n_alpha, n_beta) = molecule.spin_electron_counts()?;
    let n_elec = n_alpha + n_beta;
    let n_basis = basis.n_basis();
    let e_nn = molecule.nuclear_repulsion_energy();

    let ints = compute_one_electron_integrals(molecule, basis)?;
    let orth = ints
        .overlap
        .build_orthogonalizer(config.overlap_threshold)?;
    let n_indep = orth.n_independent;
    if n_alpha > n_indep {
        return Err(EngineError::InvalidBasisSet {
            basis: basis.name.clone(),
            reason: format!(
                "n_alpha ({n_alpha}) exceeds linearly independent basis functions ({n_indep})"
            ),
        });
    }

    let schwarz = SchwarzMatrix::compute(basis)?;
    let x = &orth.x;
    let xt = x.transpose();

    // Initial orbitals and alpha/beta densities (shared spatial orbitals C: 0..n_beta doubly, n_beta..n_alpha singly)
    let (mut c_mo, mut orb_energies) = match config.guess {
        InitialGuess::Core => {
            let h_orth = backend.matmul(&xt, &ints.core_hamiltonian)?.matmul(x)?;
            let eig = backend.symmetric_eigh(&h_orth)?;
            (backend.matmul(x, &eig.eigenvectors)?, eig.eigenvalues)
        }
        InitialGuess::Sad => {
            let sad_tot = build_sad_density(molecule, basis, backend)?;
            let mut pa_sad = Matrix64::zeros(n_basis, n_basis);
            let mut pb_sad = Matrix64::zeros(n_basis, n_basis);
            let fa = (n_alpha as f64) / (n_elec.max(1) as f64);
            let fb = (n_beta as f64) / (n_elec.max(1) as f64);
            for r in 0..n_basis {
                for c in 0..n_basis {
                    let v = sad_tot.get(r, c);
                    pa_sad.set(r, c, fa * v);
                    pb_sad.set(r, c, fb * v);
                }
            }
            let (j_tot, _) = build_jk_direct(basis, &schwarz, &sad_tot, config.eri_threshold)?;
            let (_, ka) = build_jk_direct(basis, &schwarz, &pa_sad, config.eri_threshold)?;
            let (_, kb) = build_jk_direct(basis, &schwarz, &pb_sad, config.eri_threshold)?;
            let mut f0 = Matrix64::zeros(n_basis, n_basis);
            for r in 0..n_basis {
                for c in 0..n_basis {
                    f0.set(
                        r,
                        c,
                        ints.core_hamiltonian.get(r, c) + j_tot.get(r, c)
                            - 0.5 * (ka.get(r, c) + kb.get(r, c)),
                    );
                }
            }
            let f_orth = backend.matmul(&xt, &f0)?.matmul(x)?;
            let eig = backend.symmetric_eigh(&f_orth)?;
            (backend.matmul(x, &eig.eigenvectors)?, eig.eigenvalues)
        }
    };

    let mut pa = build_occ_density(&c_mo, n_alpha, backend)?;
    let mut pb = build_occ_density(&c_mo, n_beta, backend)?;
    let mut p_tot = add_matrices(&pa, &pb);

    let eri_cache = molecular_integrals::try_build_eri_cache(
        basis,
        &schwarz,
        config.eri_threshold,
        None,
        config.eri_cache_budget_bytes,
    )?;

    let mut diis = DiisExtrapolator::new(config.diis_subspace);
    let mut cycles = Vec::with_capacity(config.max_cycles);
    let mut prev_energy = 0.0;
    let mut converged = false;

    for cycle in 1..=config.max_cycles {
        if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
            return Err(EngineError::Numerical("ROHF cancelled by caller".into()));
        }

        let (j_tot, _) = if let Some(ref cache) = eri_cache {
            cache.contract_jk(basis, &p_tot)?
        } else {
            build_jk_direct(basis, &schwarz, &p_tot, config.eri_threshold)?
        };
        let (_, ka) = if let Some(ref cache) = eri_cache {
            cache.contract_jk(basis, &pa)?
        } else {
            build_jk_direct(basis, &schwarz, &pa, config.eri_threshold)?
        };
        let (_, kb) = if let Some(ref cache) = eri_cache {
            cache.contract_jk(basis, &pb)?
        } else {
            build_jk_direct(basis, &schwarz, &pb, config.eri_threshold)?
        };

        let mut fa = Matrix64::zeros(n_basis, n_basis);
        let mut fb = Matrix64::zeros(n_basis, n_basis);
        for r in 0..n_basis {
            for c in 0..n_basis {
                let hj = ints.core_hamiltonian.get(r, c) + j_tot.get(r, c);
                fa.set(r, c, hj - ka.get(r, c));
                fb.set(r, c, hj - kb.get(r, c));
            }
        }

        // Exact ROHF energy: 0.5 * (Tr(Pa(H+Fa)) + Tr(Pb(H+Fb))) + E_nn + E_ext
        let ha_plus_fa = add_matrices(&ints.core_hamiltonian, &fa);
        let hb_plus_fb = add_matrices(&ints.core_hamiltonian, &fb);
        let mut e_elec = 0.5 * (pa.frobenius_dot(&ha_plus_fa)? + pb.frobenius_dot(&hb_plus_fb)?);
        if let Some(ext) = ext_pot {
            let (e_ext, v_ext) = ext.evaluate(&matrix_to_row_major(&p_tot), n_basis)?;
            e_elec += e_ext;
            let v_mat = Matrix64::from_row_major(n_basis, n_basis, &v_ext)?;
            fa = add_matrices(&fa, &v_mat);
            fb = add_matrices(&fb, &v_mat);
        }
        let total_energy = e_elec + e_nn;

        // Build Roothaan / Guest-Saunders effective Fock matrix R_AO in AO basis
        let r_ao =
            build_roothaan_ao_fock(&fa, &fb, &c_mo, &ints.overlap, n_beta, n_alpha, backend)?;

        // Pulay DIIS commutator error: X^T (R_AO P_tot S - S P_tot R_AO) X
        let rps = backend.matmul(&r_ao, &p_tot)?.matmul(&ints.overlap)?;
        let spr = backend.matmul(&ints.overlap, &p_tot)?.matmul(&r_ao)?;
        let err_ao = sub_matrices(&rps, &spr);
        let err_orth = backend.matmul(&xt, &err_ao)?.matmul(x)?;

        let (maybe_r_diis, max_diis_err) = diis.push_and_extrapolate(r_ao.clone(), err_orth);
        let r_diis = if cycle >= 2 {
            maybe_r_diis.unwrap_or(r_ao)
        } else {
            r_ao
        };

        let r_orth = backend.matmul(&xt, &r_diis)?.matmul(x)?;
        let eig = backend.symmetric_eigh(&r_orth)?;
        orb_energies = eig.eigenvalues;
        c_mo = backend.matmul(x, &eig.eigenvectors)?;

        let new_pa = build_occ_density(&c_mo, n_alpha, backend)?;
        let new_pb = build_occ_density(&c_mo, n_beta, backend)?;
        let rms_dp = 0.5 * (rms_difference(&new_pa, &pa) + rms_difference(&new_pb, &pb));
        let delta_e = if cycle == 1 {
            total_energy
        } else {
            total_energy - prev_energy
        };
        prev_energy = total_energy;
        pa = new_pa;
        pb = new_pb;
        p_tot = add_matrices(&pa, &pb);

        let rec = ScfCycleRecord {
            cycle,
            electronic_energy_ha: e_elec,
            total_energy_ha: total_energy,
            delta_energy_ha: delta_e,
            rms_density_change: rms_dp,
            max_diis_error: max_diis_err,
        };
        on_cycle(&rec);
        cycles.push(rec);

        let e_ok = delta_e.abs() < config.energy_tol;
        let d_ok = !config.require_density_rms || rms_dp < config.density_rms_tol;
        let c_ok = config.commutator_tol.is_none_or(|tol| max_diis_err < tol);
        if cycle > 1 && e_ok && d_ok && c_ok {
            converged = true;
            break;
        }
    }

    if !converged {
        return Err(EngineError::Numerical(format!(
            "ROHF failed to converge within {} cycles (last dE = {:.3e})",
            config.max_cycles,
            cycles.last().map_or(0.0, |c| c.delta_energy_ha)
        )));
    }

    let final_cycle = cycles.last().expect("at least one cycle");
    let kinetic_e = p_tot.frobenius_dot(&ints.kinetic)?;
    let n_open = n_alpha - n_beta;
    let s_tot = 0.5 * (n_open as f64);
    let s2_exact = s_tot * (s_tot + 1.0);

    let (mulliken_charges, mulliken_spin) =
        compute_rohf_mulliken(molecule, basis, &pa, &pb, &ints.overlap, backend)?;
    let (dipole_au, dipole_debye) = compute_dipole(molecule, &p_tot, &ints)?;

    Ok(RohfResult {
        spin_kind: SpinKind::RestrictedOpenShell,
        n_electrons: n_elec,
        n_alpha,
        n_beta,
        n_basis,
        n_independent: n_indep,
        nuclear_repulsion_ha: e_nn,
        electronic_energy_ha: final_cycle.electronic_energy_ha,
        total_energy_ha: final_cycle.total_energy_ha,
        kinetic_energy_ha: kinetic_e,
        s_squared_exact: s2_exact,
        s_squared_expectation: s2_exact,
        converged,
        cycles,
        orbital_energies_ha: orb_energies,
        mo_coefficients: matrix_to_row_major(&c_mo),
        alpha_density_matrix: matrix_to_row_major(&pa),
        beta_density_matrix: matrix_to_row_major(&pb),
        mulliken_charges,
        mulliken_spin_densities: mulliken_spin,
        dipole_au,
        dipole_debye,
    })
}

fn build_roothaan_ao_fock(
    fa: &Matrix64,
    fb: &Matrix64,
    c_mo: &Matrix64,
    overlap: &Matrix64,
    n_c: usize,
    n_o_end: usize,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    let ct = c_mo.transpose();
    let fa_mo = backend.matmul(&ct, fa)?.matmul(c_mo)?;
    let fb_mo = backend.matmul(&ct, fb)?.matmul(c_mo)?;
    let n_indep = c_mo.ncols();

    let mut r_mo = Matrix64::zeros(n_indep, n_indep);
    for i in 0..n_indep {
        for j in 0..n_indep {
            let val = 0.5 * (fa_mo.get(i, j) + fb_mo.get(i, j));
            r_mo.set(i, j, val);
        }
    }
    // Core-Open off-diagonal block: F_beta
    for i in 0..n_c {
        for j in n_c..n_o_end {
            let v = fb_mo.get(i, j);
            r_mo.set(i, j, v);
            r_mo.set(j, i, v);
        }
    }
    // Open-Virtual off-diagonal block: F_alpha
    for i in n_c..n_o_end {
        for j in n_o_end..n_indep {
            let v = fa_mo.get(i, j);
            r_mo.set(i, j, v);
            r_mo.set(j, i, v);
        }
    }

    let sc = backend.matmul(overlap, c_mo)?;
    backend.matmul(&sc, &r_mo)?.matmul(&sc.transpose())
}

fn build_occ_density(
    mo: &Matrix64,
    n_occ: usize,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    let n_basis = mo.nrows();
    if n_occ == 0 {
        return Ok(Matrix64::zeros(n_basis, n_basis));
    }
    let mut c_occ = Matrix64::zeros(n_basis, n_occ);
    for r in 0..n_basis {
        for c in 0..n_occ {
            c_occ.set(r, c, mo.get(r, c));
        }
    }
    backend.matmul(&c_occ, &c_occ.transpose())
}

fn compute_rohf_mulliken(
    molecule: &Molecule,
    basis: &BasisSet,
    pa: &Matrix64,
    pb: &Matrix64,
    overlap: &Matrix64,
    backend: &dyn ComputeBackend,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let pas = backend.matmul(pa, overlap)?;
    let pbs = backend.matmul(pb, overlap)?;
    let mut elec_pop = vec![0.0; molecule.atoms.len()];
    let mut spin_pop = vec![0.0; molecule.atoms.len()];
    for (ao_idx, bf) in basis.functions.iter().enumerate() {
        let a = pas.get(ao_idx, ao_idx);
        let b = pbs.get(ao_idx, ao_idx);
        elec_pop[bf.atom_index] += a + b;
        spin_pop[bf.atom_index] += a - b;
    }
    let charges = molecule
        .atoms
        .iter()
        .zip(elec_pop.iter())
        .map(|(atom, &pop)| atom.nuclear_charge - pop)
        .collect();
    Ok((charges, spin_pop))
}

fn compute_dipole(
    molecule: &Molecule,
    density: &Matrix64,
    ints: &OneElectronIntegrals,
) -> Result<([f64; 3], f64)> {
    let mut mu_nuc = [0.0; 3];
    for atom in &molecule.atoms {
        for q in 0..3 {
            mu_nuc[q] += atom.nuclear_charge * atom.position_bohr.0[q];
        }
    }
    let dx = mu_nuc[0] - density.frobenius_dot(&ints.dipole_x)?;
    let dy = mu_nuc[1] - density.frobenius_dot(&ints.dipole_y)?;
    let dz = mu_nuc[2] - density.frobenius_dot(&ints.dipole_z)?;
    let dip_au = [dx, dy, dz];
    let norm_au = (dx * dx + dy * dy + dz * dz).sqrt();
    Ok((dip_au, norm_au * AU_TO_DEBYE))
}
