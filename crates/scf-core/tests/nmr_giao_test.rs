//! Self-contained invariant and physics tests for HF GIAO NMR shieldings (Stages 1C & 1D).

use basis_sets::load_builtin_basis;
use compute_backend::CpuReferenceBackend;
use molecule_model::{Atom, Molecule};
use quantum_types::{ANGSTROM_TO_BOHR, Bohr3, Charge, Element, SpinMultiplicity};
use scf_core::{RhfConfig, compute_nmr_shielding, compute_nmr_shielding_giao, run_rhf};

fn atom_ang(sym: &str, x: f64, y: f64, z: f64) -> Atom {
    Atom::from_bohr(
        Element::from_symbol(sym).unwrap(),
        Bohr3([
            x * ANGSTROM_TO_BOHR,
            y * ANGSTROM_TO_BOHR,
            z * ANGSTROM_TO_BOHR,
        ]),
    )
}

fn water_mol() -> Molecule {
    Molecule::new(
        "H2O",
        vec![
            atom_ang("O", 0.0, 0.0, 0.1173),
            atom_ang("H", 0.0, 0.7572, -0.4692),
            atom_ang("H", 0.0, -0.7572, -0.4692),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

fn ch4_mol() -> Molecule {
    let a = 0.629_118;
    Molecule::new(
        "CH4",
        vec![
            atom_ang("C", 0.0, 0.0, 0.0),
            atom_ang("H", a, a, a),
            atom_ang("H", a, -a, -a),
            atom_ang("H", -a, a, -a),
            atom_ang("H", -a, -a, a),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

fn nh3_mol() -> Molecule {
    let r = 0.9397_f64;
    let s32 = 3.0_f64.sqrt() / 2.0;
    Molecule::new(
        "NH3",
        vec![
            atom_ang("N", 0.0, 0.0, 0.116),
            atom_ang("H", 0.0, r, -0.271),
            atom_ang("H", r * s32, -0.5 * r, -0.271),
            atom_ang("H", -r * s32, -0.5 * r, -0.271),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

#[test]
fn giao_gauge_origin_independence_h2o() {
    let mol = water_mol();
    let basis = load_builtin_basis("6-31G(d)", &mol, None).unwrap();
    let backend = CpuReferenceBackend::default();
    let cfg = RhfConfig {
        energy_tol: 1.0e-12,
        density_rms_tol: 1.0e-10,
        require_density_rms: true,
        ..RhfConfig::default()
    };
    let rhf = run_rhf(&mol, &basis, &backend, &cfg, None, |_| {}).unwrap();

    let n1 = compute_nmr_shielding_giao(&mol, &basis, &rhf, [0.0, 0.0, 0.0], 1.0e-10).unwrap();
    let n2 = compute_nmr_shielding_giao(&mol, &basis, &rhf, [10.0, -25.0, 50.0], 1.0e-10).unwrap();

    let mut max_diff = 0.0_f64;
    for (a1, a2) in n1.atom_shieldings.iter().zip(n2.atom_shieldings.iter()) {
        println!(
            "H2O/6-31G(d) {} {:2}: iso(O1)={:10.4} iso(O2)={:10.4} (diff={:.3e} ppm) [dia={:.3}, para={:.3}]",
            a1.atom_index + 1,
            a1.symbol,
            a1.isotropic_ppm,
            a2.isotropic_ppm,
            (a1.isotropic_ppm - a2.isotropic_ppm).abs(),
            a1.diamagnetic_iso_ppm,
            a1.paramagnetic_iso_ppm
        );
        let td: Vec<f64> = (0..9)
            .map(|k| a2.tensor_ppm[k] - a1.tensor_ppm[k])
            .collect();
        println!("   tensor O1 = {:?}", a1.tensor_ppm);
        println!("   tensor diff O2-O1 = {td:?}");
        for &val in td.iter().take(9) {
            max_diff = max_diff.max(val.abs());
        }
    }
    println!("Max tensor gauge-origin diff = {max_diff:.3e} ppm");
    assert!(
        max_diff < 1.0e-6,
        "GIAO gauge-origin independence failed: {max_diff:.3e} ppm"
    );
}

#[test]
fn giao_symmetry_equivalences_and_lamb_limit() {
    let backend = CpuReferenceBackend::default();
    let cfg = RhfConfig {
        energy_tol: 1.0e-12,
        density_rms_tol: 1.0e-10,
        require_density_rms: true,
        ..RhfConfig::default()
    };

    // CH4: all 4 H equal
    let ch4 = ch4_mol();
    let b_ch4 = load_builtin_basis("6-31G(d)", &ch4, None).unwrap();
    let r_ch4 = run_rhf(&ch4, &b_ch4, &backend, &cfg, None, |_| {}).unwrap();
    let nmr_ch4 = compute_nmr_shielding(&ch4, &b_ch4, &r_ch4).unwrap();
    let h0 = nmr_ch4.atom_shieldings[1].isotropic_ppm;
    for (i, atom) in nmr_ch4.atom_shieldings.iter().enumerate().take(5).skip(1) {
        let d = (atom.isotropic_ppm - h0).abs();
        assert!(d < 1.0e-4, "CH4 H{i} symmetry diff {d:.3e} ppm");
    }
    println!(
        "CH4/6-31G(d): C={:.4} ppm, H={:.4} ppm (sym ok)",
        nmr_ch4.atom_shieldings[0].isotropic_ppm, h0
    );

    // NH3: all 3 H equal
    let nh3 = nh3_mol();
    let b_nh3 = load_builtin_basis("6-31G(d)", &nh3, None).unwrap();
    let r_nh3 = run_rhf(&nh3, &b_nh3, &backend, &cfg, None, |_| {}).unwrap();
    let nmr_nh3 = compute_nmr_shielding(&nh3, &b_nh3, &r_nh3).unwrap();
    let nh0 = nmr_nh3.atom_shieldings[1].isotropic_ppm;
    for (i, atom) in nmr_nh3.atom_shieldings.iter().enumerate().take(4).skip(1) {
        let d = (atom.isotropic_ppm - nh0).abs();
        assert!(d < 1.0e-4, "NH3 H{i} symmetry diff {d:.3e} ppm");
    }
    println!(
        "NH3/6-31G(d): N={:.4} ppm, H={:.4} ppm (sym ok)",
        nmr_nh3.atom_shieldings[0].isotropic_ppm, nh0
    );

    // Closed-shell atom He (Lamb limit: para == 0, iso == dia ~ 59.9 ppm)
    let he = Molecule::new(
        "He",
        vec![atom_ang("He", 0.0, 0.0, 0.0)],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap();
    let b_he = load_builtin_basis("cc-pVTZ", &he, None).unwrap();
    let r_he = run_rhf(&he, &b_he, &backend, &cfg, None, |_| {}).unwrap();
    let nmr_he = compute_nmr_shielding(&he, &b_he, &r_he).unwrap();
    let sh = &nmr_he.atom_shieldings[0];
    println!(
        "He/cc-pVTZ: iso={:.4} ppm, dia={:.4} ppm, para={:.3e} ppm",
        sh.isotropic_ppm, sh.diamagnetic_iso_ppm, sh.paramagnetic_iso_ppm
    );
    assert!(
        sh.paramagnetic_iso_ppm.abs() < 1.0e-6,
        "He paramagnetic term nonzero: {}",
        sh.paramagnetic_iso_ppm
    );
    assert!(
        (sh.isotropic_ppm - 59.9).abs() < 1.0,
        "He Lamb limit off: {}",
        sh.isotropic_ppm
    );
}

#[test]
fn giao_basis_convergence_water() {
    let mol = water_mol();
    let backend = CpuReferenceBackend::default();
    let cfg = RhfConfig {
        energy_tol: 1.0e-11,
        density_rms_tol: 1.0e-9,
        require_density_rms: true,
        ..RhfConfig::default()
    };
    for basis_name in ["STO-3G", "6-31G(d)", "def2-SVP", "def2-TZVP"] {
        let basis = load_builtin_basis(basis_name, &mol, None).unwrap();
        let rhf = run_rhf(&mol, &basis, &backend, &cfg, None, |_| {}).unwrap();
        let t0 = std::time::Instant::now();
        let nmr = compute_nmr_shielding(&mol, &basis, &rhf).unwrap();
        let dt = t0.elapsed().as_secs_f64();
        println!(
            "Water {:9} (n={:2}): O={:8.3} ppm, H={:7.3} ppm, time={dt:.3} s",
            basis_name,
            basis.n_basis(),
            nmr.atom_shieldings[0].isotropic_ppm,
            nmr.atom_shieldings[1].isotropic_ppm
        );
    }
}
