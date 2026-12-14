use basis_sets::{BasisConvention, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use dft_core::{DftConfig, GridLevel, XcFunctional, run_rks};
use geometry_optimizer::{
    InternalPrimitive, IrcDirection, ModRedundantAction, ModRedundantSpec, OptAlgorithm, OptConfig,
    OptThresholdPreset, ScanMode, build_redundant_internals, evaluate_internals_and_b,
    optimize_geometry, optimize_mod_redundant, optimize_ts, qst_initial_guess, run_coordinate_scan,
    run_irc, step_internals_to_cartesian,
};
use gradients::{dft_gradient, rhf_gradient};
use molecule_model::{Atom, Molecule};
use quantum_types::{ANGSTROM_TO_BOHR, Bohr3, Charge, Element, SpinMultiplicity};
use scf_core::{RhfConfig, run_rhf};

#[test]
fn optimizes_distorted_h2o_rhf_and_b3lyp_to_stationary_equilibrium() {
    let backend = CpuReferenceBackend::detect();
    // Distorted H2O (~1.05 A O-H, ~98 deg)
    let distorted = Molecule::new(
        "H2O_distorted",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, 0.15]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, 0.79, -0.50]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, -0.79, -0.50]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("H2O");

    // 1) RHF / STO-3G optimization
    let rhf_cfg = RhfConfig {
        energy_tol: 1.0e-10,
        density_rms_tol: 1.0e-9,
        ..Default::default()
    };

    let opt_cfg = OptConfig::from_preset(OptThresholdPreset::Normal);
    let res_rhf = optimize_geometry(
        &distorted,
        &opt_cfg,
        |mol| {
            let basis = load_builtin_basis("sto-3g", mol, Some(BasisConvention::Cartesian))?;
            let scf = run_rhf(mol, &basis, &backend, &rhf_cfg, None, |_| {})?;
            let grad = rhf_gradient(mol, &basis, &scf, rhf_cfg.eri_threshold)?;
            Ok((scf.total_energy_ha, grad))
        },
        |_| {},
    )
    .expect("RHF Opt");
    assert!(res_rhf.converged, "RHF Opt failed to converge");
    assert!(
        res_rhf.steps.len() <= 20,
        "RHF Opt took {} steps",
        res_rhf.steps.len()
    );
    let r_oh = res_rhf.final_molecule.atoms[0]
        .position_bohr
        .distance(res_rhf.final_molecule.atoms[1].position_bohr)
        * quantum_types::BOHR_TO_ANGSTROM;
    // Known RHF/STO-3G equilibrium r(O-H) ~ 0.9894 A
    assert!(
        (r_oh - 0.9894).abs() < 1.0e-3,
        "unexpected RHF/STO-3G O-H bond length: {r_oh} A"
    );

    // 2) RKS B3LYP / 6-31G(d) optimization
    let dft_cfg = DftConfig {
        functional: XcFunctional::B3lyp,
        grid: GridLevel::Fine,
        energy_tol: 1.0e-10,
        density_rms_tol: 1.0e-9,
        ..Default::default()
    };
    let _ = Bohr3([0.0, 0.0, 0.0]);

    let res_dft = optimize_geometry(
        &distorted,
        &opt_cfg,
        |mol| {
            let basis = load_builtin_basis("6-31g(d)", mol, Some(BasisConvention::Cartesian))?;
            let dft = run_rks(mol, &basis, &backend, &dft_cfg, None, |_| {})?;
            let grad = dft_gradient(mol, &basis, &dft, dft_cfg.grid, dft_cfg.eri_threshold)?;
            Ok((dft.total_energy_ha, grad))
        },
        |_| {},
    )
    .expect("B3LYP Opt");
    assert!(res_dft.converged, "B3LYP Opt failed to converge");
    assert!(res_dft.final_gradient.max_abs_component < 5.0e-4);

    // 3) ML-Kriging surrogate-assisted Opt=ML on RHF/STO-3G
    let ml_cfg = OptConfig::from_preset(OptThresholdPreset::Normal)
        .with_algorithm(OptAlgorithm::MlKrigingBfgs);
    let res_ml = optimize_geometry(
        &distorted,
        &ml_cfg,
        |mol| {
            let basis = load_builtin_basis("sto-3g", mol, Some(BasisConvention::Cartesian))?;
            let scf = run_rhf(mol, &basis, &backend, &rhf_cfg, None, |_| {})?;
            let grad = rhf_gradient(mol, &basis, &scf, rhf_cfg.eri_threshold)?;
            Ok((scf.total_energy_ha, grad))
        },
        |_| {},
    )
    .expect("ML Opt");
    assert!(res_ml.converged, "ML Opt failed to converge");
    assert!(
        (res_ml.final_energy_ha - res_rhf.final_energy_ha).abs() < 1.0e-8,
        "Opt=ML converged energy differs from BFGS"
    );
}

#[test]
fn wilson_b_matrix_mod_redundant_scan_qst2_ts_and_irc_work() {
    let backend = CpuReferenceBackend::detect();
    let rhf_cfg = RhfConfig {
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-10,
        ..Default::default()
    };

    // 1) Wilson B-matrix central FD check on non-planar H2O2
    let h2o2 = Molecule::new(
        "H2O2",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [-0.70, 0.0, 0.0]),
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.70, 0.0, 0.0]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [-0.95, 0.90, 0.15]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.95, -0.40, 0.85]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("H2O2");
    let (prims, _) = build_redundant_internals(
        &h2o2,
        &[ModRedundantSpec {
            primitive: InternalPrimitive::Dihedral(2, 0, 1, 3),
            action: ModRedundantAction::Build,
        }],
    );
    let (q0, b0) = evaluate_internals_and_b(&h2o2, &prims);
    let fd_eps = 1.0e-5;
    for a in 0..h2o2.atoms.len() {
        for c in 0..3 {
            let mut ap = h2o2.atoms.clone();
            let mut am = h2o2.atoms.clone();
            ap[a].position_bohr.0[c] += fd_eps;
            am[a].position_bohr.0[c] -= fd_eps;
            let mp = Molecule::new("p", ap, Charge(0), SpinMultiplicity(1)).expect("mp");
            let mm = Molecule::new("m", am, Charge(0), SpinMultiplicity(1)).expect("mm");
            let (qp, _) = evaluate_internals_and_b(&mp, &prims);
            let (qm, _) = evaluate_internals_and_b(&mm, &prims);
            for m in 0..prims.len() {
                let mut dq = qp[m] - qm[m];
                if prims[m].is_dihedral() {
                    while dq > std::f64::consts::PI {
                        dq -= 2.0 * std::f64::consts::PI;
                    }
                    while dq < -std::f64::consts::PI {
                        dq += 2.0 * std::f64::consts::PI;
                    }
                }
                let fd = dq / (2.0 * fd_eps);
                assert!(
                    (b0.get(m, 3 * a + c) - fd).abs() < 1.0e-5,
                    "Wilson B mismatch row {m} col {}: {} vs {fd}",
                    3 * a + c,
                    b0.get(m, 3 * a + c)
                );
            }
        }
    }

    // Check internal step round-trip on torsion
    let dih_idx = prims
        .iter()
        .position(|p| p.is_dihedral())
        .expect("dihedral present");
    let mut dq_step = vec![0.0; prims.len()];
    dq_step[dih_idx] = 0.25;
    let h2o2_rot = step_internals_to_cartesian(&h2o2, &prims, &dq_step).expect("step");
    let (q_rot, _) = evaluate_internals_and_b(&h2o2_rot, &prims);
    assert!((q_rot[dih_idx] - (q0[dih_idx] + 0.25)).abs() < 1.0e-7);

    // 2) ModRedundant freeze & relaxed scan on H2O
    let h2o = Molecule::new(
        "H2O",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, 0.12]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, 0.75, -0.47]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, -0.75, -0.47]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("H2O");
    let r0_bohr = h2o.atoms[0]
        .position_bohr
        .distance(h2o.atoms[1].position_bohr);
    let mods = vec![ModRedundantSpec {
        primitive: InternalPrimitive::Bond(0, 1),
        action: ModRedundantAction::Freeze,
    }];
    let eval_rhf = |mol: &Molecule| {
        let basis = load_builtin_basis("sto-3g", mol, Some(BasisConvention::Cartesian))?;
        let scf = run_rhf(mol, &basis, &backend, &rhf_cfg, None, |_| {})?;
        let grad = rhf_gradient(mol, &basis, &scf, rhf_cfg.eri_threshold)?;
        Ok((scf.total_energy_ha, grad))
    };
    let opt_cfg = OptConfig::from_preset(OptThresholdPreset::Normal);
    let mod_res = optimize_mod_redundant(&h2o, &mods, &opt_cfg, eval_rhf, |_| {}).expect("mod opt");
    assert!(mod_res.converged);
    let r_final = mod_res.final_molecule.atoms[0]
        .position_bohr
        .distance(mod_res.final_molecule.atoms[1].position_bohr);
    assert!((r_final - r0_bohr).abs() < 1.0e-7);

    let scan_mods = vec![ModRedundantSpec {
        primitive: InternalPrimitive::Bond(0, 1),
        action: ModRedundantAction::Scan {
            n_steps: 2,
            step_size_au: 0.05 * ANGSTROM_TO_BOHR,
        },
    }];
    let scan_res = run_coordinate_scan(
        &mod_res.final_molecule,
        &scan_mods,
        ScanMode::Relaxed,
        &opt_cfg,
        eval_rhf,
    )
    .expect("relaxed scan");
    assert_eq!(scan_res.points.len(), 3);
    assert!(
        (scan_res.points[2].parameter_values_au[0] - (r0_bohr + 0.10 * ANGSTROM_TO_BOHR)).abs()
            < 1.0e-6
    );

    // 3) QST2 + Opt=TS + IRC on H2O linear inversion barrier (bent+ <-> linear TS <-> bent-)
    let bent_plus = Molecule::new(
        "H2O_plus",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, 0.0]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, 0.90, -0.30]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, -0.90, -0.30]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("bent+");
    let bent_minus = Molecule::new(
        "H2O_minus",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, 0.0]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, 0.90, 0.30]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, -0.90, 0.30]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("bent-");
    let ts_guess = Molecule::new(
        "H2O_ts_guess",
        vec![
            Atom::from_angstrom(Element::from_symbol("O").expect("O"), [0.0, 0.0, 0.02]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, 0.93, -0.02]),
            Atom::from_angstrom(Element::from_symbol("H").expect("H"), [0.0, -0.93, -0.02]),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("ts_guess");
    let (qst_guess, tangent) =
        qst_initial_guess(&bent_plus, &bent_minus, Some(&ts_guess), 5, eval_rhf).expect("qst3");
    let ts_res =
        optimize_ts(&qst_guess, &opt_cfg, tangent.as_deref(), eval_rhf, |_| {}).expect("opt ts");
    assert!(ts_res.converged, "TS failed to converge");
    assert_eq!(ts_res.n_negative_eigenvalues, 1);

    let irc = run_irc(
        &ts_res.final_molecule,
        IrcDirection::Both,
        5,
        0.15,
        eval_rhf,
    )
    .expect("irc");
    assert!(irc.points.len() >= 5);
    assert!(irc.points.first().expect("first").energy_ha < irc.ts_energy_ha);
    assert!(irc.points.last().expect("last").energy_ha < irc.ts_energy_ha);
}
