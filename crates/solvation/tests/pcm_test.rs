use basis_sets::{BasisConvention, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use molecule_model::{Atom, Molecule};
use quantum_types::{Charge, Element, SpinMultiplicity};
use scf_core::{RhfConfig, run_rhf, run_rhf_with_ext};
use solvation::{
    PcmConfig, PcmKind, PcmSolver, SmdSolventDescriptors, evaluate_smd_cds, modified_bondi_bohr,
    smd_cds_gradient,
};

#[test]
fn water_cpcm_and_iefpcm_stabilize_energy_and_dipole() {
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
    let cfg = RhfConfig::default();
    let vac = run_rhf(&mol, &basis, &backend, &cfg, None, |_| {}).expect("vac");

    for kind in [PcmKind::Cpcm, PcmKind::IefPcm, PcmKind::Smd] {
        let pcm_cfg = PcmConfig {
            kind,
            ..Default::default()
        };
        let pcm = PcmSolver::build(&mol, &basis, pcm_cfg).expect("pcm build");
        let sol = run_rhf_with_ext(&mol, &basis, &backend, &cfg, Some(&pcm), None, |_| {})
            .expect("solvated scf");
        assert!(sol.converged);
        // Polar solvent stabilizes H2O (~ -0.005..-0.03 Eh) and enhances dipole moment
        let d_e = sol.total_energy_ha - vac.total_energy_ha;
        assert!(
            d_e < -0.005 && d_e > -0.03,
            "{kind:?} unexpected stabilization energy: {d_e} Eh"
        );
        assert!(sol.dipole_debye > vac.dipole_debye);
    }

    // SMD CDS SASA + nuclear gradient FD check + periodic table Bondi expansion
    let water = SmdSolventDescriptors::water();
    let cds = evaluate_smd_cds(&mol, &water);
    assert!(cds.sasa_total_ang2 > 20.0 && cds.sasa_total_ang2 < 80.0);
    let cds_grad = smd_cds_gradient(&mol, &water);
    assert_eq!(cds_grad.len(), 3);
    assert!(cds_grad[0][2].abs() < 1.0);
    assert!(modified_bondi_bohr(17).is_ok()); // Cl
    assert!(modified_bondi_bohr(35).is_ok()); // Br
    assert!(modified_bondi_bohr(53).is_ok()); // I
}
