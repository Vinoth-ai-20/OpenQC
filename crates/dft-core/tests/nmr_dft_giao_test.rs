//! Self-contained invariant and guard tests for closed-shell **RKS DFT GIAO** NMR (Stage 2).

use basis_sets::load_builtin_basis;
use compute_backend::CpuReferenceBackend;
use dft_core::{DftConfig, GridLevel, XcFunctional, compute_rks_nmr_shielding_giao, run_rks};
use molecule_model::{Atom, Molecule};
use quantum_types::{Charge, Element, SpinMultiplicity};
use scf_core::DEFAULT_CPHF_MAG_TOL;

fn atom_ang(sym: &str, x: f64, y: f64, z: f64) -> Atom {
    Atom::from_angstrom(Element::from_symbol(sym).unwrap(), [x, y, z])
}

fn h2o_mol() -> Molecule {
    Molecule::new(
        "H2O",
        vec![
            atom_ang("O", 0.0, 0.0, 0.117297420569),
            atom_ang("H", 0.0, 0.757199671081, -0.469168514187),
            atom_ang("H", 0.0, -0.757199671081, -0.469168514187),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

fn ch4_mol() -> Molecule {
    let a = 0.629118;
    Molecule::new(
        "CH4",
        vec![
            atom_ang("C", 0.0, 0.0, 0.0),
            atom_ang("H", a, a, a),
            atom_ang("H", -a, -a, a),
            atom_ang("H", -a, a, -a),
            atom_ang("H", a, -a, -a),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

#[test]
fn dft_giao_gauge_origin_independence_lda_gga_hybrid() {
    let backend = CpuReferenceBackend::default();
    let mol = h2o_mol();
    let basis = load_builtin_basis("6-31G(d)", &mol, None).unwrap();
    let o1 = [0.0, 0.0, 0.0];
    let o2 = [10.0, -25.0, 50.0];

    for func in [
        XcFunctional::Svwn5,
        XcFunctional::Pbe,
        XcFunctional::Blyp,
        XcFunctional::B3lyp,
        XcFunctional::Pbe0,
    ] {
        let cfg = DftConfig {
            functional: func,
            grid: GridLevel::UltraFine,
            energy_tol: 1.0e-11,
            density_rms_tol: 1.0e-10,
            require_density_rms: true,
            ..DftConfig::default()
        };
        let rks = run_rks(&mol, &basis, &backend, &cfg, None, |_| {}).unwrap();
        let n1 = compute_rks_nmr_shielding_giao(
            &mol,
            &basis,
            &rks,
            GridLevel::UltraFine,
            o1,
            DEFAULT_CPHF_MAG_TOL,
        )
        .unwrap();
        let n2 = compute_rks_nmr_shielding_giao(
            &mol,
            &basis,
            &rks,
            GridLevel::UltraFine,
            o2,
            DEFAULT_CPHF_MAG_TOL,
        )
        .unwrap();
        let mut max_diff = 0.0_f64;
        for (a1, a2) in n1.atom_shieldings.iter().zip(&n2.atom_shieldings) {
            for k in 0..9 {
                max_diff = max_diff.max((a2.tensor_ppm[k] - a1.tensor_ppm[k]).abs());
            }
        }
        println!(
            "{:6} H2O/6-31G(d): O={:.4} ppm, H={:.4} ppm, max_tensor_gauge_diff={:.3e} ppm",
            func.name(),
            n1.atom_shieldings[0].isotropic_ppm,
            n1.atom_shieldings[1].isotropic_ppm,
            max_diff
        );
        assert!(
            max_diff < 1.0e-4,
            "{} GIAO gauge-origin independence failed: {max_diff:.3e} ppm",
            func.name()
        );
    }
}

#[test]
fn dft_giao_symmetry_lamb_and_guards() {
    let backend = CpuReferenceBackend::default();

    // CH4 B3LYP/6-31G(d): all 4 H equal
    let ch4 = ch4_mol();
    let b_ch4 = load_builtin_basis("6-31G(d)", &ch4, None).unwrap();
    let cfg = DftConfig {
        functional: XcFunctional::B3lyp,
        grid: GridLevel::UltraFine,
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-10,
        require_density_rms: true,
        ..DftConfig::default()
    };
    let r_ch4 = run_rks(&ch4, &b_ch4, &backend, &cfg, None, |_| {}).unwrap();
    let n_ch4 = compute_rks_nmr_shielding_giao(
        &ch4,
        &b_ch4,
        &r_ch4,
        GridLevel::UltraFine,
        [0.0, 0.0, 0.0],
        DEFAULT_CPHF_MAG_TOL,
    )
    .unwrap();
    let h0 = n_ch4.atom_shieldings[1].isotropic_ppm;
    for (i, a) in n_ch4.atom_shieldings.iter().enumerate().skip(1) {
        let d = (a.isotropic_ppm - h0).abs();
        assert!(d < 1.0e-3, "CH4 B3LYP H{i} symmetry diff {d:.3e} ppm");
    }
    println!(
        "CH4 B3LYP/6-31G(d): C={:.4} ppm, H={:.4} ppm (sym ok)",
        n_ch4.atom_shieldings[0].isotropic_ppm, h0
    );

    // He B3LYP/def2-TZVP Lamb limit (para == 0)
    let he = Molecule::new(
        "He",
        vec![atom_ang("He", 0.0, 0.0, 0.0)],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap();
    let b_he = load_builtin_basis("def2-TZVP", &he, None).unwrap();
    let r_he = run_rks(&he, &b_he, &backend, &cfg, None, |_| {}).unwrap();
    let n_he = compute_rks_nmr_shielding_giao(
        &he,
        &b_he,
        &r_he,
        GridLevel::UltraFine,
        [0.0, 0.0, 0.0],
        DEFAULT_CPHF_MAG_TOL,
    )
    .unwrap();
    let sh = &n_he.atom_shieldings[0];
    println!(
        "He B3LYP/def2-TZVP: iso={:.4} ppm, dia={:.4} ppm, para={:.3e} ppm",
        sh.isotropic_ppm, sh.diamagnetic_iso_ppm, sh.paramagnetic_iso_ppm
    );
    assert!(sh.paramagnetic_iso_ppm.abs() < 1.0e-8);

    // Explicit guards for meta-GGA and RSH
    for func in [
        XcFunctional::Tpss,
        XcFunctional::M062x,
        XcFunctional::Wb97xd,
    ] {
        let c = DftConfig {
            functional: func,
            grid: GridLevel::Coarse,
            ..DftConfig::default()
        };
        let r = run_rks(&he, &b_he, &backend, &c, None, |_| {}).unwrap();
        let err = compute_rks_nmr_shielding_giao(
            &he,
            &b_he,
            &r,
            GridLevel::Coarse,
            [0.0, 0.0, 0.0],
            DEFAULT_CPHF_MAG_TOL,
        )
        .unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("not yet supported"),
            "unexpected error for {}: {msg}",
            func.name()
        );
    }
}
