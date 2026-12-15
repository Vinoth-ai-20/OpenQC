//! Superposition of Atomic Densities (SAD) initial guess via spherically averaged
//! fractional-occupation single-atom SCF.

use std::collections::HashMap;

use basis_sets::{AtomicEcp, BasisConvention, BasisSet, ContractedShell};
use compute_backend::ComputeBackend;
use linear_algebra::{DEFAULT_OVERLAP_THRESHOLD, Matrix64};
use molecular_integrals::{SchwarzMatrix, build_jk_direct, compute_one_electron_integrals};
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, Charge, Element, Result, SpinMultiplicity};

type ShellKeyList = Vec<(u8, bool, Vec<(u64, u64)>)>;
type EcpKeyData = (usize, Vec<(i8, Vec<(i32, u64, u64)>)>);

#[derive(Hash, PartialEq, Eq)]
struct SadAtomKey {
    atomic_number: u8,
    spherical: bool,
    shells: ShellKeyList,
    ecp: Option<EcpKeyData>,
}

fn make_sad_key(
    z: u8,
    convention: BasisConvention,
    shells: &[ContractedShell],
    ecp: Option<&AtomicEcp>,
) -> SadAtomKey {
    let sh = shells
        .iter()
        .map(|s| {
            (
                s.angular_momentum.0,
                s.is_spherical,
                s.primitives
                    .iter()
                    .map(|p| (p.exponent.to_bits(), p.coefficient.to_bits()))
                    .collect(),
            )
        })
        .collect();
    let ecp_k = ecp.map(|e| {
        (
            e.n_core_electrons,
            e.channels
                .iter()
                .map(|ch| {
                    (
                        ch.angular_momentum,
                        ch.terms
                            .iter()
                            .map(|t| (t.r_power, t.exponent.to_bits(), t.coefficient.to_bits()))
                            .collect(),
                    )
                })
                .collect(),
        )
    });
    SadAtomKey {
        atomic_number: z,
        spherical: matches!(convention, BasisConvention::Spherical),
        shells: sh,
        ecp: ecp_k,
    }
}

/// Build the block-diagonal molecular SAD density matrix $P_{\text{SAD}} = \bigoplus_A P^{(Z_A)}$.
pub fn build_sad_density(
    molecule: &Molecule,
    basis: &BasisSet,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    use std::sync::{Mutex, OnceLock};
    static SAD_CACHE: OnceLock<Mutex<HashMap<SadAtomKey, Matrix64>>> = OnceLock::new();
    let global_cache = SAD_CACHE.get_or_init(|| Mutex::new(HashMap::new()));

    let n_basis = basis.n_basis();
    let mut p_mol = Matrix64::zeros(n_basis, n_basis);
    let mut cache: HashMap<u8, Matrix64> = HashMap::new();

    for (atom_idx, atom) in molecule.atoms.iter().enumerate() {
        let z = atom.element.atomic_number;
        if let std::collections::hash_map::Entry::Vacant(e) = cache.entry(z) {
            let atom_shells: Vec<ContractedShell> = basis
                .shells
                .iter()
                .filter(|s| s.atom_index == atom_idx)
                .map(|s| ContractedShell {
                    atom_index: 0,
                    center_bohr: Bohr3::new(0.0, 0.0, 0.0),
                    angular_momentum: s.angular_momentum,
                    primitives: s.primitives.clone(),
                    is_spherical: s.is_spherical,
                })
                .collect();
            let atom_ecp = basis.ecp_for_atom(atom_idx).map(|ecp| AtomicEcp {
                atom_index: 0,
                center_bohr: Bohr3::new(0.0, 0.0, 0.0),
                n_core_electrons: ecp.n_core_electrons,
                channels: ecp.channels.clone(),
            });
            let key = make_sad_key(z, basis.convention, &atom_shells, atom_ecp.as_ref());
            let cached = {
                let guard = global_cache.lock().unwrap_or_else(|err| err.into_inner());
                guard.get(&key).cloned()
            };
            let p_atom = if let Some(hit) = cached {
                hit
            } else {
                let computed = compute_spherical_atom_density(
                    atom.element,
                    atom_shells,
                    atom_ecp,
                    basis.convention,
                    backend,
                )?;
                let mut guard = global_cache.lock().unwrap_or_else(|err| err.into_inner());
                guard.insert(key, computed.clone());
                computed
            };
            e.insert(p_atom);
        }

        let p_atom = &cache[&z];
        let ao_indices: Vec<usize> = basis
            .functions
            .iter()
            .filter(|bf| bf.atom_index == atom_idx)
            .map(|bf| bf.index)
            .collect();
        if ao_indices.len() == p_atom.nrows() {
            for (r_loc, &r_glob) in ao_indices.iter().enumerate() {
                for (c_loc, &c_glob) in ao_indices.iter().enumerate() {
                    p_mol.set(r_glob, c_glob, p_atom.get(r_loc, c_loc));
                }
            }
        }
    }

    Ok(p_mol)
}

fn compute_spherical_atom_density(
    element: Element,
    shells: Vec<ContractedShell>,
    atom_ecp: Option<AtomicEcp>,
    convention: BasisConvention,
    backend: &dyn ComputeBackend,
) -> Result<Matrix64> {
    if shells.is_empty() {
        return Ok(Matrix64::zeros(0, 0));
    }
    let n_core = atom_ecp.as_ref().map_or(0, |e| e.n_core_electrons);
    let n_val = i32::from(element.atomic_number) - (n_core as i32);
    if n_val <= 0 {
        let nb: usize = shells.iter().map(ContractedShell::n_functions).sum();
        return Ok(Matrix64::zeros(nb, nb));
    }
    // Single-atom Molecule struct bypasses Molecule::new spin-parity check for odd Z_eff
    // by using Charge/Multiplicity compatible with parity purely to carry atomic Z_eff and position.
    let parity_mult = if n_val % 2 == 0 { 1 } else { 2 };
    let mut atom_mol = Molecule::new(
        element.symbol,
        vec![
            Atom::from_bohr(element, Bohr3::new(0.0, 0.0, 0.0))
                .with_nuclear_charge(f64::from(n_val)),
        ],
        Charge(0),
        SpinMultiplicity(parity_mult),
    )?;
    let atom_basis = match atom_ecp {
        Some(ecp) => BasisSet::from_shells_and_ecps("sad-atom", convention, shells, vec![ecp])?,
        None => BasisSet::from_shells("sad-atom", convention, shells)?,
    };
    atom_basis.apply_ecps_to_molecule(&mut atom_mol)?;
    let one_e = compute_one_electron_integrals(&atom_mol, &atom_basis)?;
    let ortho = one_e
        .overlap
        .build_orthogonalizer(DEFAULT_OVERLAP_THRESHOLD)?;
    let schwarz = SchwarzMatrix::compute(&atom_basis)?;
    let n_elec = f64::from(n_val);
    let n_b = atom_basis.n_basis();

    let mut density = Matrix64::zeros(n_b, n_b);
    let mut fock = one_e.core_hamiltonian.clone();

    for cycle in 0..24 {
        if cycle > 0 {
            let (j_mat, k_mat) = build_jk_direct(&atom_basis, &schwarz, &density, 1.0e-12)?;
            for r in 0..n_b {
                for c in 0..n_b {
                    fock.set(
                        r,
                        c,
                        one_e.core_hamiltonian.get(r, c) + j_mat.get(r, c) - 0.5 * k_mat.get(r, c),
                    );
                }
            }
        }

        let _setup =
            quantum_types::stage_timers::scope(quantum_types::stage_timers::Stage::SetupAndBasis);
        let f_orth = backend
            .matmul(&ortho.x.transpose(), &fock)?
            .matmul(&ortho.x)?;
        let eig = backend.symmetric_eigh(&f_orth)?;
        let mo = backend.matmul(&ortho.x, &eig.eigenvectors)?;
        let occ = fractional_shell_occupations(&eig.eigenvalues, n_elec);

        let mut new_d = Matrix64::zeros(n_b, n_b);
        for (k, &n_k) in occ.iter().enumerate() {
            if n_k <= 0.0 {
                continue;
            }
            for r in 0..n_b {
                let cr = mo.get(r, k);
                for c in 0..n_b {
                    new_d.add_assign_at(r, c, n_k * cr * mo.get(c, k));
                }
            }
        }

        if cycle > 0 {
            let mut max_diff = 0.0_f64;
            for r in 0..n_b {
                for c in 0..n_b {
                    max_diff = max_diff.max((new_d.get(r, c) - density.get(r, c)).abs());
                    // 0.5 damping ensures smooth convergence for open-shell fractional occupations
                    new_d.set(r, c, 0.5 * new_d.get(r, c) + 0.5 * density.get(r, c));
                }
            }
            density = new_d;
            if max_diff < 1.0e-8 {
                break;
            }
        } else {
            density = new_d;
        }
    }

    Ok(density)
}

/// Assign electrons across degenerate atomic orbital groups so spherical symmetry is preserved.
fn fractional_shell_occupations(eigenvalues: &[f64], total_electrons: f64) -> Vec<f64> {
    let mut occ = vec![0.0; eigenvalues.len()];
    let mut remaining = total_electrons;
    let mut start = 0;

    while start < eigenvalues.len() && remaining > 1.0e-12 {
        let e0 = eigenvalues[start];
        let mut end = start + 1;
        while end < eigenvalues.len() && (eigenvalues[end] - e0).abs() < 1.0e-3 {
            end += 1;
        }
        let deg = (end - start) as f64;
        let capacity = 2.0 * deg;
        let fill = remaining.min(capacity);
        let per_orb = fill / deg;
        for slot in &mut occ[start..end] {
            *slot = per_orb;
        }
        remaining -= fill;
        start = end;
    }
    occ
}
