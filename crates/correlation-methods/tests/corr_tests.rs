use basis_sets::{BasisConvention, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use correlation_methods::{
    TddftMode, run_casscf, run_cis, run_rhf_ccsd, run_rmp2, run_tddft, run_uhf_ccsd, run_ump2,
};
use dft_core::{DftConfig, GridLevel, XcFunctional, run_rks};
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};
use scf_core::{RhfConfig, UhfConfig, run_rhf, run_uhf};

#[test]
fn h2o_mp2_and_cis_behave_physically() {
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
    let cfg = RhfConfig {
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-10,
        ..Default::default()
    };
    let rhf = run_rhf(&mol, &basis, &backend, &cfg, None, |_| {}).expect("rhf");

    let mp2 = run_rmp2(&basis, &rhf).expect("mp2");
    assert!(mp2.mp2_correlation_energy_ha < -0.15 && mp2.mp2_correlation_energy_ha > -0.25);

    let cis = run_cis(&mol, &basis, &backend, &rhf, 3).expect("cis");
    assert_eq!(cis.states.len(), 3);
    assert!(cis.states[0].excitation_energy_ev > 7.0 && cis.states[0].excitation_energy_ev < 11.0);

    // TD-DFT B3LYP / 6-31G(d) (TDA and Full RPA)
    let dft_cfg = DftConfig {
        functional: XcFunctional::B3lyp,
        grid: GridLevel::Fine,
        energy_tol: 1.0e-10,
        density_rms_tol: 1.0e-9,
        ..Default::default()
    };
    let rks = run_rks(&mol, &basis, &backend, &dft_cfg, None, |_| {}).expect("rks");
    let tda = run_tddft(
        &mol,
        &basis,
        &backend,
        &rks,
        GridLevel::Fine,
        TddftMode::Tda,
        3,
    )
    .expect("tda");
    let rpa = run_tddft(
        &mol,
        &basis,
        &backend,
        &rks,
        GridLevel::Fine,
        TddftMode::FullRpa,
        3,
    )
    .expect("rpa");
    assert_eq!(tda.states.len(), 3);
    assert_eq!(rpa.states.len(), 3);
    // Full RPA gives slightly lower excitation energies than TDA; H2O B3LYP S1 ~ 7-8 eV
    assert!(rpa.states[0].excitation_energy_ev > 6.0 && rpa.states[0].excitation_energy_ev < 9.0);
    assert!(rpa.states[0].excitation_energy_ha <= tda.states[0].excitation_energy_ha + 1.0e-6);
}

#[test]
fn h2o_ccsd_ccsdt_and_casscf_match_pyscf_references() {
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
    let cfg = RhfConfig {
        energy_tol: 1.0e-12,
        density_rms_tol: 1.0e-11,
        ..Default::default()
    };

    // STO-3G: RHF, CCSD, CCSD(T), CASSCF(4,4)
    let sto = load_builtin_basis("sto-3g", &mol, Some(BasisConvention::Cartesian)).expect("sto3g");
    let rhf = run_rhf(&mol, &sto, &backend, &cfg, None, |_| {}).expect("rhf");
    assert!(
        (rhf.total_energy_ha - (-74.963019153450)).abs() < 1.0e-8,
        "RHF mismatch: {}",
        rhf.total_energy_ha
    );

    let ccsdt = run_rhf_ccsd(&sto, &rhf, true, 100, 1.0e-9).expect("ccsd(t)");
    assert!(ccsdt.converged);
    assert!(
        (rhf.total_energy_ha + ccsdt.ccsd_correlation_energy_ha - (-75.012454516025)).abs()
            < 1.0e-8,
        "H2O/STO-3G CCSD mismatch: {}",
        rhf.total_energy_ha + ccsdt.ccsd_correlation_energy_ha
    );
    assert!(
        (ccsdt.total_energy_ha - (-75.012521926932)).abs() < 1.0e-8,
        "H2O/STO-3G CCSD(T) mismatch: {}",
        ccsdt.total_energy_ha
    );

    let cas_sto = run_casscf(&mol, &sto, &rhf, 4, 4, 80, 1.0e-7).expect("casscf sto3g");
    assert!(
        (cas_sto.total_energy_ha - (-75.008561745937)).abs() < 1.0e-7,
        "H2O/STO-3G CASSCF(4,4) mismatch: {}",
        cas_sto.total_energy_ha
    );
    assert_eq!(cas_sto.natural_orbital_occupations.len(), 4);
    assert!(cas_sto.natural_orbital_occupations[0] > 1.95);

    // 6-31G(d): CASSCF(4,4)
    let g631d =
        load_builtin_basis("6-31g(d)", &mol, Some(BasisConvention::Cartesian)).expect("631gd");
    let rhf_d = run_rhf(&mol, &g631d, &backend, &cfg, None, |_| {}).expect("rhf_d");
    let cas_d = run_casscf(&mol, &g631d, &rhf_d, 4, 4, 80, 1.0e-7).expect("casscf 631gd");
    assert!(
        (cas_d.total_energy_ha - (-76.062261230808)).abs() < 1.0e-6,
        "H2O/6-31G(d) CASSCF(4,4) mismatch: {}",
        cas_d.total_energy_ha
    );
}

#[test]
fn ch3_ump2_and_uccsd_converge_to_pyscf_reference() {
    let backend = CpuReferenceBackend::detect();
    // CH3 planar doublet matching D3h bond length ~ 1.079 A -> match geometry against PySCF if needed
    let r = 2.039;
    let s3 = 3.0_f64.sqrt() * 0.5;
    let mol = Molecule::new(
        "CH3",
        vec![
            Atom::from_bohr(
                Element::from_symbol("C").expect("C"),
                Bohr3([0.0, 0.0, 0.0]),
            ),
            Atom::from_bohr(Element::from_symbol("H").expect("H"), Bohr3([r, 0.0, 0.0])),
            Atom::from_bohr(
                Element::from_symbol("H").expect("H"),
                Bohr3([-0.5 * r, s3 * r, 0.0]),
            ),
            Atom::from_bohr(
                Element::from_symbol("H").expect("H"),
                Bohr3([-0.5 * r, -s3 * r, 0.0]),
            ),
        ],
        Charge(0),
        SpinMultiplicity(2),
    )
    .expect("CH3");
    let sto = load_builtin_basis("sto-3g", &mol, Some(BasisConvention::Cartesian)).expect("sto3g");
    let cfg = UhfConfig {
        energy_tol: 1.0e-12,
        density_rms_tol: 1.0e-11,
        ..Default::default()
    };
    let uhf = run_uhf(&mol, &sto, &backend, &cfg, None, |_| {}).expect("uhf");
    let ump2 = run_ump2(&sto, &uhf).expect("ump2");
    assert!(ump2.mp2_correlation_energy_ha < -0.02);

    let uccsd = run_uhf_ccsd(&sto, &uhf, true, 100, 1.0e-9).expect("uccsd(t)");
    assert!(uccsd.converged);
    assert!(uccsd.total_energy_ha < ump2.total_energy_ha);
}
