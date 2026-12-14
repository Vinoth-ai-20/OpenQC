use basis_sets::{BasisConvention, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use molecule_model::{Atom, Molecule};
use quantum_types::{Charge, Element, SpinMultiplicity};
use scf_core::{RohfConfig, UhfConfig, run_rohf, run_uhf};

#[test]
fn rohf_matches_exact_spin_eigenstate_and_bounds_uhf() {
    let backend = CpuReferenceBackend::detect();
    let o2 = Molecule::new(
        "O2",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, -0.604]),
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, 0.604]),
        ],
        Charge(0),
        SpinMultiplicity(3),
    )
    .expect("O2");
    let basis =
        load_builtin_basis("6-31g(d)", &o2, Some(BasisConvention::Cartesian)).expect("basis");
    let rohf = run_rohf(&o2, &basis, &backend, &RohfConfig::default(), None, |_| {}).expect("rohf");
    let uhf = run_uhf(&o2, &basis, &backend, &UhfConfig::default(), None, |_| {}).expect("uhf");

    assert!(rohf.converged);
    assert!((rohf.s_squared_expectation - 2.0).abs() < 1.0e-12);
    // Variational principle: E(ROHF) >= E(UHF)
    assert!(
        rohf.total_energy_ha >= uhf.total_energy_ha - 1.0e-10,
        "ROHF {} < UHF {}",
        rohf.total_energy_ha,
        uhf.total_energy_ha
    );
}
