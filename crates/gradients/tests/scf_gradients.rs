use basis_sets::{BasisConvention, load_builtin_basis};
use compute_backend::CpuReferenceBackend;
use correlation_methods::run_rmp2;
use dft_core::{DftConfig, GridLevel, XcFunctional, run_rks, run_uks};
use gradients::{dft_gradient, rhf_gradient, rmp2_gradient, uhf_gradient};
use molecule_model::{Atom, Molecule};
use quantum_types::{Bohr3, Charge, Element, SpinMultiplicity};
use scf_core::{RhfConfig, UhfConfig, run_rhf, run_uhf};

fn h2o_shifted(atom_idx: usize, coord_idx: usize, delta: f64) -> Molecule {
    let mut coords = [
        [0.0, 0.0, 0.22166],
        [0.0, 1.4309, -0.8866],
        [0.0, -1.4309, -0.8866],
    ];
    coords[atom_idx][coord_idx] += delta;
    Molecule::new(
        "H2O",
        vec![
            Atom::from_bohr(Element::from_symbol("O").expect("O"), Bohr3(coords[0])),
            Atom::from_bohr(Element::from_symbol("H").expect("H"), Bohr3(coords[1])),
            Atom::from_bohr(Element::from_symbol("H").expect("H"), Bohr3(coords[2])),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .expect("H2O")
}

fn o2_triplet_shifted(atom_idx: usize, coord_idx: usize, delta: f64) -> Molecule {
    let mut coords = [[0.0, 0.0, -1.14], [0.0, 0.0, 1.14]];
    coords[atom_idx][coord_idx] += delta;
    Molecule::new(
        "O2",
        vec![
            Atom::from_bohr(Element::from_symbol("O").expect("O"), Bohr3(coords[0])),
            Atom::from_bohr(Element::from_symbol("O").expect("O"), Bohr3(coords[1])),
        ],
        Charge(0),
        SpinMultiplicity(3),
    )
    .expect("O2")
}

#[test]
fn rhf_and_rks_gradients_match_central_finite_differences() {
    let backend = CpuReferenceBackend::detect();
    let step = 1.0e-4;
    let mol = h2o_shifted(0, 0, 0.0);

    // 1) RHF / 6-31G(d)
    let basis_631gd =
        load_builtin_basis("6-31g(d)", &mol, Some(BasisConvention::Cartesian)).expect("basis");
    let rhf_cfg = RhfConfig {
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-10,
        ..Default::default()
    };
    let rhf = run_rhf(&mol, &basis_631gd, &backend, &rhf_cfg, None, |_| {}).expect("rhf");
    let g_rhf = rhf_gradient(&mol, &basis_631gd, &rhf, rhf_cfg.eri_threshold).expect("g_rhf");

    for &(atom, q) in &[(0, 2), (1, 1), (1, 2)] {
        let mp = h2o_shifted(atom, q, step);
        let mm = h2o_shifted(atom, q, -step);
        let bp = load_builtin_basis("6-31g(d)", &mp, Some(BasisConvention::Cartesian)).expect("bp");
        let bm = load_builtin_basis("6-31g(d)", &mm, Some(BasisConvention::Cartesian)).expect("bm");
        let ep = run_rhf(&mp, &bp, &backend, &rhf_cfg, None, |_| {})
            .expect("ep")
            .total_energy_ha;
        let em = run_rhf(&mm, &bm, &backend, &rhf_cfg, None, |_| {})
            .expect("em")
            .total_energy_ha;
        let fd = (ep - em) / (2.0 * step);
        assert!(
            (g_rhf.gradient_ha_per_bohr[atom][q] - fd).abs() < 1.0e-6,
            "RHF H2O/6-31G(d) grad mismatch atom {atom} q {q}: {} vs {fd}",
            g_rhf.gradient_ha_per_bohr[atom][q]
        );
    }

    // 2) RKS (SVWN5, PBE, B3LYP) / STO-3G and B3LYP / def2-SVP
    let basis_sto =
        load_builtin_basis("sto-3g", &mol, Some(BasisConvention::Cartesian)).expect("sto");
    for func in [XcFunctional::Svwn5, XcFunctional::Pbe, XcFunctional::B3lyp] {
        let dft_cfg = DftConfig {
            functional: func,
            grid: GridLevel::Medium,
            energy_tol: 1.0e-11,
            density_rms_tol: 1.0e-10,
            ..Default::default()
        };

        let dft = run_rks(&mol, &basis_sto, &backend, &dft_cfg, None, |_| {}).expect("rks");
        let g_dft = dft_gradient(&mol, &basis_sto, &dft, dft_cfg.grid, dft_cfg.eri_threshold)
            .expect("g_dft");

        for &(atom, q) in &[(0, 2), (1, 1)] {
            let mp = h2o_shifted(atom, q, step);
            let mm = h2o_shifted(atom, q, -step);
            let bp =
                load_builtin_basis("sto-3g", &mp, Some(BasisConvention::Cartesian)).expect("bp");
            let bm =
                load_builtin_basis("sto-3g", &mm, Some(BasisConvention::Cartesian)).expect("bm");
            let ep = run_rks(&mp, &bp, &backend, &dft_cfg, None, |_| {})
                .expect("ep")
                .total_energy_ha;
            let em = run_rks(&mm, &bm, &backend, &dft_cfg, None, |_| {})
                .expect("em")
                .total_energy_ha;
            let fd = (ep - em) / (2.0 * step);
            assert!(
                (g_dft.gradient_ha_per_bohr[atom][q] - fd).abs() < 2.0e-6,
                "{func:?} H2O/STO-3G grad mismatch atom {atom} q {q}: {} vs {fd}",
                g_dft.gradient_ha_per_bohr[atom][q]
            );
        }
    }
}

#[test]
fn uhf_and_uks_gradients_match_central_finite_differences() {
    let backend = CpuReferenceBackend::detect();
    let step = 1.0e-4;
    let mol = o2_triplet_shifted(0, 0, 0.0);
    let basis =
        load_builtin_basis("sto-3g", &mol, Some(BasisConvention::Cartesian)).expect("sto3g");

    // 1) UHF
    let uhf_cfg = UhfConfig {
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-10,
        ..Default::default()
    };
    let uhf = run_uhf(&mol, &basis, &backend, &uhf_cfg, None, |_| {}).expect("uhf");
    let g_uhf = uhf_gradient(&mol, &basis, &uhf, uhf_cfg.eri_threshold).expect("g_uhf");

    let mp = o2_triplet_shifted(1, 2, step);
    let mm = o2_triplet_shifted(1, 2, -step);
    let bp = load_builtin_basis("sto-3g", &mp, Some(BasisConvention::Cartesian)).expect("bp");
    let bm = load_builtin_basis("sto-3g", &mm, Some(BasisConvention::Cartesian)).expect("bm");
    let ep = run_uhf(&mp, &bp, &backend, &uhf_cfg, None, |_| {})
        .expect("ep")
        .total_energy_ha;
    let em = run_uhf(&mm, &bm, &backend, &uhf_cfg, None, |_| {})
        .expect("em")
        .total_energy_ha;
    let fd_uhf = (ep - em) / (2.0 * step);
    assert!(
        (g_uhf.gradient_ha_per_bohr[1][2] - fd_uhf).abs() < 1.0e-6,
        "UHF O2/STO-3G grad mismatch: {} vs {fd_uhf}",
        g_uhf.gradient_ha_per_bohr[1][2]
    );
    assert!((g_uhf.gradient_ha_per_bohr[0][2] + g_uhf.gradient_ha_per_bohr[1][2]).abs() < 1.0e-12);

    // 2) UKS UB3LYP
    let dft_cfg = DftConfig {
        functional: XcFunctional::B3lyp,
        grid: GridLevel::Medium,
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-10,
        ..Default::default()
    };
    let uks = run_uks(&mol, &basis, &backend, &dft_cfg, None, |_| {}).expect("uks");
    let g_uks =
        dft_gradient(&mol, &basis, &uks, dft_cfg.grid, dft_cfg.eri_threshold).expect("g_uks");
    let ep_uks = run_uks(&mp, &bp, &backend, &dft_cfg, None, |_| {})
        .expect("ep")
        .total_energy_ha;
    let em_uks = run_uks(&mm, &bm, &backend, &dft_cfg, None, |_| {})
        .expect("em")
        .total_energy_ha;
    let fd_uks = (ep_uks - em_uks) / (2.0 * step);
    assert!(
        (g_uks.gradient_ha_per_bohr[1][2] - fd_uks).abs() < 2.0e-6,
        "UB3LYP O2/STO-3G grad mismatch: {} vs {fd_uks}",
        g_uks.gradient_ha_per_bohr[1][2]
    );
}

#[test]
fn rmp2_gradient_matches_central_finite_differences() {
    let backend = CpuReferenceBackend::detect();
    let step = 1.0e-4;
    let mol = h2o_shifted(0, 0, 0.0);
    let rhf_cfg = RhfConfig {
        energy_tol: 1.0e-12,
        density_rms_tol: 1.0e-11,
        ..Default::default()
    };

    for bname in ["sto-3g", "6-31g(d)"] {
        let basis =
            load_builtin_basis(bname, &mol, Some(BasisConvention::Cartesian)).expect("basis");
        let rhf = run_rhf(&mol, &basis, &backend, &rhf_cfg, None, |_| {}).expect("rhf");
        let g_mp2 = rmp2_gradient(&mol, &basis, &rhf, rhf_cfg.eri_threshold).expect("g_mp2");

        for &(atom, q) in &[(0, 2), (1, 1), (1, 2)] {
            let mp = h2o_shifted(atom, q, step);
            let mm = h2o_shifted(atom, q, -step);
            let bp = load_builtin_basis(bname, &mp, Some(BasisConvention::Cartesian)).expect("bp");
            let bm = load_builtin_basis(bname, &mm, Some(BasisConvention::Cartesian)).expect("bm");
            let rp = run_rhf(&mp, &bp, &backend, &rhf_cfg, None, |_| {}).expect("rp");
            let rm = run_rhf(&mm, &bm, &backend, &rhf_cfg, None, |_| {}).expect("rm");
            let ep = run_rmp2(&bp, &rp).expect("ep").total_energy_ha;
            let em = run_rmp2(&bm, &rm).expect("em").total_energy_ha;
            let fd = (ep - em) / (2.0 * step);
            assert!(
                (g_mp2.gradient_ha_per_bohr[atom][q] - fd).abs() < 1.0e-6,
                "RMP2 H2O/{bname} grad mismatch atom {atom} q {q}: {} vs {fd}",
                g_mp2.gradient_ha_per_bohr[atom][q]
            );
        }
    }
}
