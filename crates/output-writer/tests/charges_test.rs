use basis_sets::{BasisConvention, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use molecule_model::{Atom, Molecule};
use output_writer::{EspGridKind, compute_esp_charges};
use quantum_types::{Charge, Element, SpinMultiplicity};
use scf_core::{RhfConfig, run_rhf};

#[test]
fn h2o_chelpg_and_mk_esp_charges_conserve_charge_and_reproduce_dipole() {
    let backend = CpuReferenceBackend::detect();
    let mol = Molecule::new(
        "H2O",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, 0.1173]),
            Atom::from_angstrom(
                Element::from_symbol("H").expect("H"),
                [0.0, 0.7572, -0.4692],
            ),
            Atom::from_angstrom(
                Element::from_symbol("H").expect("H"),
                [0.0, -0.7572, -0.4692],
            ),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("H2O");
    let basis =
        load_builtin_basis("6-31g(d)", &mol, Some(BasisConvention::Cartesian)).expect("basis");
    let rhf = run_rhf(&mol, &basis, &backend, &RhfConfig::default(), None, |_| {}).expect("rhf");

    for kind in [EspGridKind::ChelpG, EspGridKind::MerzKollman] {
        let res = compute_esp_charges(&mol, &basis, &rhf.density_matrix, kind).expect("esp");
        assert!(res.n_grid_points > 50);
        let q_sum: f64 = res.atomic_charges.iter().sum();
        assert!(q_sum.abs() < 1.0e-8, "{kind:?} charge sum: {q_sum}");
        assert!(res.atomic_charges[0] < -0.5);
        assert!(res.atomic_charges[1] > 0.25);
        assert!(
            (res.atomic_charges[1] - res.atomic_charges[2]).abs() < 1.0e-5,
            "symmetric H charges should match"
        );
        assert!(
            (res.fitted_dipole_debye - res.qm_dipole_debye).abs() < 0.25,
            "{kind:?} dipole fit mismatch: {} vs {}",
            res.fitted_dipole_debye,
            res.qm_dipole_debye
        );
    }
}
