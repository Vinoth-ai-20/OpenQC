use basis_sets::{BasisConvention, load_builtin_aux_basis, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use correlation_methods::{run_df_rmp2, run_rmp2};
use dft_core::{DftConfig, GridLevel, XcFunctional, run_rks_with_artifacts_and_df};
use molecular_integrals::{DEFAULT_DF_METRIC_CUTOFF, DEFAULT_DF_SCHWARZ_TOL, DfIntegrals};
use molecule_model::{Atom, Molecule};
use quantum_types::{Charge, Element, SpinMultiplicity};
use scf_core::{RhfConfig, run_rhf_with_ext_and_df};

fn water() -> Molecule {
    let o = Element::from_symbol("O").unwrap();
    let h = Element::from_symbol("H").unwrap();
    Molecule::new(
        "H2O",
        vec![
            Atom::from_angstrom(o, [0.0, 0.0, 0.1173]),
            Atom::from_angstrom(h, [0.0, 0.7572, -0.4692]),
            Atom::from_angstrom(h, [0.0, -0.7572, -0.4692]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

#[test]
fn df_rhf_pbe_b3lyp_and_rimp2_match_conventional_on_water() {
    let mol = water();
    let backend = CpuReferenceBackend::detect();
    let orb = load_builtin_basis("def2-SVP", &mol, Some(BasisConvention::Spherical)).unwrap();
    let aux_jk = load_builtin_aux_basis("def2-universal-JKFIT", &mol, None).unwrap();
    let aux_ri = load_builtin_aux_basis("def2-SVP-RIFIT", &mol, None).unwrap();

    let df_jk = DfIntegrals::build(
        &orb,
        &aux_jk,
        DEFAULT_DF_SCHWARZ_TOL,
        DEFAULT_DF_METRIC_CUTOFF,
        None,
    )
    .unwrap();
    let df_ri = DfIntegrals::build(
        &orb,
        &aux_ri,
        DEFAULT_DF_SCHWARZ_TOL,
        DEFAULT_DF_METRIC_CUTOFF,
        None,
    )
    .unwrap();

    // 1. RHF vs DF-RHF (RI-JK)
    let rhf_cfg = RhfConfig::default();
    let rhf_ex =
        run_rhf_with_ext_and_df(&mol, &orb, &backend, &rhf_cfg, None, None, None, |_| {}).unwrap();
    let rhf_df = run_rhf_with_ext_and_df(
        &mol,
        &orb,
        &backend,
        &rhf_cfg,
        None,
        Some(&df_jk),
        None,
        |_| {},
    )
    .unwrap();
    let d_rhf = (rhf_df.total_energy_ha - rhf_ex.total_energy_ha).abs();
    println!(
        "H2O/def2-SVP RHF: exact={:.10} RI-JK={:.10} |d|={d_rhf:.3e}",
        rhf_ex.total_energy_ha, rhf_df.total_energy_ha
    );
    assert!(d_rhf < 1.0e-4, "RI-JK RHF error too large: {d_rhf:.3e}");

    // 2. PBE vs RI-J PBE
    let pbe_cfg = DftConfig {
        functional: XcFunctional::Pbe,
        grid: GridLevel::Fine,
        ..DftConfig::default()
    };
    let (pbe_ex, _) =
        run_rks_with_artifacts_and_df(&mol, &orb, &backend, &pbe_cfg, None, None, None, |_| {})
            .unwrap();
    let (pbe_df, _) = run_rks_with_artifacts_and_df(
        &mol,
        &orb,
        &backend,
        &pbe_cfg,
        None,
        Some(&df_jk),
        None,
        |_| {},
    )
    .unwrap();
    let d_pbe = (pbe_df.total_energy_ha - pbe_ex.total_energy_ha).abs();
    println!(
        "H2O/def2-SVP PBE: exact={:.10} RI-J={:.10} |d|={d_pbe:.3e}",
        pbe_ex.total_energy_ha, pbe_df.total_energy_ha
    );
    assert!(d_pbe < 1.0e-4, "RI-J PBE error too large: {d_pbe:.3e}");

    // 3. B3LYP vs RI-JK B3LYP
    let b3_cfg = DftConfig {
        functional: XcFunctional::B3lyp,
        grid: GridLevel::Fine,
        ..DftConfig::default()
    };
    let (b3_ex, _) =
        run_rks_with_artifacts_and_df(&mol, &orb, &backend, &b3_cfg, None, None, None, |_| {})
            .unwrap();
    let (b3_df, _) = run_rks_with_artifacts_and_df(
        &mol,
        &orb,
        &backend,
        &b3_cfg,
        None,
        Some(&df_jk),
        None,
        |_| {},
    )
    .unwrap();
    let d_b3 = (b3_df.total_energy_ha - b3_ex.total_energy_ha).abs();
    println!(
        "H2O/def2-SVP B3LYP: exact={:.10} RI-JK={:.10} |d|={d_b3:.3e}",
        b3_ex.total_energy_ha, b3_df.total_energy_ha
    );
    assert!(d_b3 < 1.0e-4, "RI-JK B3LYP error too large: {d_b3:.3e}");

    // 4. MP2 vs RI-MP2 (with def2-SVP-RIFIT on exact RHF orbitals)
    let mp2_ex = run_rmp2(&orb, &rhf_ex).unwrap();
    let mp2_df = run_df_rmp2(&df_ri, &rhf_ex).unwrap();
    let d_mp2 = (mp2_df.mp2_correlation_energy_ha - mp2_ex.mp2_correlation_energy_ha).abs();
    println!(
        "H2O/def2-SVP MP2 corr: exact={:.10} RI-MP2={:.10} |d|={d_mp2:.3e}",
        mp2_ex.mp2_correlation_energy_ha, mp2_df.mp2_correlation_energy_ha
    );
    assert!(d_mp2 < 2.0e-4, "RI-MP2 corr error too large: {d_mp2:.3e}");

    // 5. wB97X-D with DF returns UnsupportedFeature
    let wb_cfg = DftConfig {
        functional: XcFunctional::Wb97xd,
        grid: GridLevel::Coarse,
        ..DftConfig::default()
    };
    let wb_res = run_rks_with_artifacts_and_df(
        &mol,
        &orb,
        &backend,
        &wb_cfg,
        None,
        Some(&df_jk),
        None,
        |_| {},
    );
    assert!(
        wb_res.is_err(),
        "expected UnsupportedFeature for wB97X-D with DF"
    );
}
