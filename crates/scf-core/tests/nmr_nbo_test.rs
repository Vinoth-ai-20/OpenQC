use basis_sets::{BasisConvention, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use linear_algebra::Matrix64;
use molecular_integrals::compute_one_electron_integrals;
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};
use scf_core::{
    RhfConfig, compute_nbo_analysis, compute_nmr_shielding, compute_static_polarizability, run_rhf,
};

#[test]
fn h2o_nbo_nmr_and_polarizability_behave_physically_and_are_shift_invariant() {
    let backend = CpuReferenceBackend::detect();
    let mol = Molecule::new(
        "H2O",
        vec![
            Atom::from_bohr(
                Element::from_symbol("O").expect("O"),
                Bohr3([0.0, 0.0, 0.22166]),
            ),
            Atom::from_bohr(
                Element::from_symbol("H").expect("H"),
                Bohr3([0.0, 1.4309, -0.8866]),
            ),
            Atom::from_bohr(
                Element::from_symbol("H").expect("H"),
                Bohr3([0.0, -1.4309, -0.8866]),
            ),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("H2O");
    let basis =
        load_builtin_basis("6-31g(d)", &mol, Some(BasisConvention::Cartesian)).expect("basis");
    let cfg = RhfConfig {
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-10,
        ..Default::default()
    };
    let rhf = run_rhf(&mol, &basis, &backend, &cfg, None, |_| {}).expect("rhf");

    // 1) NBO analysis
    let one_e = compute_one_electron_integrals(&mol, &basis).expect("1e");
    let p_mat = Matrix64::from_row_major(rhf.n_basis, rhf.n_basis, &rhf.density_matrix).expect("p");
    let nbo = compute_nbo_analysis(&mol, &basis, &one_e.overlap, &p_mat, None).expect("nbo");
    assert!((nbo.total_electrons_check - 10.0).abs() < 1.0e-7);
    assert!(nbo.atom_populations[0].natural_charge < -0.7);
    assert!(nbo.atom_populations[1].natural_charge > 0.35);
    assert!(nbo.wiberg_bond_indices[0][1] > 0.6 && nbo.wiberg_bond_indices[0][1] < 0.95);
    let lp_count = nbo.lewis_orbitals.iter().filter(|l| l.kind == "LP").count();
    let bd_count = nbo.lewis_orbitals.iter().filter(|l| l.kind == "BD").count();
    assert!(
        lp_count >= 1 && bd_count == 2,
        "lp={lp_count}, bd={bd_count}"
    );

    // 2) NMR shielding tensors & translation invariance
    let nmr = compute_nmr_shielding(&mol, &basis, &rhf).expect("nmr");
    let iso_o = nmr.atom_shieldings[0].isotropic_ppm;
    let iso_h1 = nmr.atom_shieldings[1].isotropic_ppm;
    let iso_h2 = nmr.atom_shieldings[2].isotropic_ppm;
    assert!(
        iso_o > 300.0 && iso_o < 400.0,
        "unexpected 17O shielding: {iso_o}"
    );
    assert!(
        iso_h1 > 20.0 && iso_h1 < 45.0,
        "unexpected 1H shielding: {iso_h1}"
    );
    assert!((iso_h1 - iso_h2).abs() < 1.0e-8);

    // Shifted geometry invariance
    let shift = [4.0, -2.5, 3.0];
    let mol_s = Molecule::new(
        "H2O_shifted",
        mol.atoms
            .iter()
            .map(|a| {
                Atom::from_bohr(
                    a.element,
                    Bohr3([
                        a.position_bohr.0[0] + shift[0],
                        a.position_bohr.0[1] + shift[1],
                        a.position_bohr.0[2] + shift[2],
                    ]),
                )
            })
            .collect(),
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("shifted");
    let basis_s =
        load_builtin_basis("6-31g(d)", &mol_s, Some(BasisConvention::Cartesian)).expect("bs");
    let rhf_s = run_rhf(&mol_s, &basis_s, &backend, &cfg, None, |_| {}).expect("rhf_s");
    let nmr_s = compute_nmr_shielding(&mol_s, &basis_s, &rhf_s).expect("nmr_s");
    assert!((nmr_s.atom_shieldings[0].isotropic_ppm - iso_o).abs() < 1.0e-5);
    assert!((nmr_s.atom_shieldings[1].isotropic_ppm - iso_h1).abs() < 1.0e-5);

    // 3) Static electric polarizability
    let pol = compute_static_polarizability(&mol, &basis, &rhf).expect("pol");
    assert!(
        pol.isotropic_au > 4.0 && pol.isotropic_au < 12.0,
        "alpha_iso = {}",
        pol.isotropic_au
    );
    assert!((pol.tensor_au[1] - pol.tensor_au[3]).abs() < 1.0e-10);
}
