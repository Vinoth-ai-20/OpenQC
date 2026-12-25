//! Self-contained physics verification tests for SwiG PCM solvation (Part C).

use basis_sets::load_builtin_basis;
use molecule_model::{Atom, Molecule};
use quantum_types::{ANGSTROM_TO_BOHR, Bohr3, Charge, Element, SpinMultiplicity};
use solvation::{PcmConfig, PcmKind, PcmSolver, modified_bondi_bohr};

fn atom_bohr(sym: &str, x: f64, y: f64, z: f64) -> Atom {
    let el = Element::from_symbol(sym).expect("valid element");
    Atom::from_bohr(el, Bohr3([x, y, z]))
}

fn atom_ang(sym: &str, x: f64, y: f64, z: f64) -> Atom {
    atom_bohr(
        sym,
        x * ANGSTROM_TO_BOHR,
        y * ANGSTROM_TO_BOHR,
        z * ANGSTROM_TO_BOHR,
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

fn formamide_mol() -> Molecule {
    Molecule::new(
        "HCONH2",
        vec![
            atom_ang("C", 0.0000, 0.4000, 0.0000),
            atom_ang("O", 1.1500, 0.8000, 0.0000),
            atom_ang("N", -1.1000, 0.9000, 0.0000),
            atom_ang("H", -0.0500, -0.7000, 0.0000),
            atom_ang("H", -1.9500, 0.3500, 0.0000),
            atom_ang("H", -1.1500, 1.9000, 0.0000),
        ],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap()
}

fn benzene_mol() -> Molecule {
    let r_c = 1.397_f64;
    let r_h = 2.481_f64;
    let mut atoms = Vec::with_capacity(12);
    for k in 0..6 {
        let th = (k as f64) * std::f64::consts::PI / 3.0;
        atoms.push(atom_ang("C", r_c * th.cos(), r_c * th.sin(), 0.0));
        atoms.push(atom_ang("H", r_h * th.cos(), r_h * th.sin(), 0.0));
    }
    Molecule::new("C6H6", atoms, Charge(0), SpinMultiplicity(1)).unwrap()
}

fn rotate_mol(mol: &Molecule, rot: [[f64; 3]; 3]) -> Molecule {
    let atoms = mol
        .atoms
        .iter()
        .map(|a| {
            let [x, y, z] = a.position_bohr.0;
            let p = [
                rot[0][0] * x + rot[0][1] * y + rot[0][2] * z,
                rot[1][0] * x + rot[1][1] * y + rot[1][2] * z,
                rot[2][0] * x + rot[2][1] * y + rot[2][2] * z,
            ];
            Atom::from_bohr(a.element, Bohr3(p))
        })
        .collect();
    Molecule::new(mol.name.clone(), atoms, mol.charge, mol.multiplicity).unwrap()
}

fn translate_mol(mol: &Molecule, shift: [f64; 3]) -> Molecule {
    let atoms = mol
        .atoms
        .iter()
        .map(|a| {
            let [x, y, z] = a.position_bohr.0;
            Atom::from_bohr(a.element, Bohr3([x + shift[0], y + shift[1], z + shift[2]]))
        })
        .collect();
    Molecule::new(mol.name.clone(), atoms, mol.charge, mol.multiplicity).unwrap()
}

#[test]
fn c1_c2_born_ion_and_charge_sum_rule() {
    // Use a single He atom (Z=2) with zero electronic density matrix (P = 0) centered at origin.
    // Its exact electrostatic potential on the sphere of radius a is Q/a with Q = +2.0.
    let ion = Molecule::new(
        "He",
        vec![atom_bohr("He", 0.0, 0.0, 0.0)],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap();
    let basis = load_builtin_basis("STO-3G", &ion, None).unwrap();
    let p_zero = vec![0.0_f64; basis.n_basis() * basis.n_basis()];
    let eps = 78.3553_f64;
    let vdw_scale = 1.2_f64;
    let radius = vdw_scale * modified_bondi_bohr(2).unwrap();
    let q_total = 2.0_f64;

    let born_cpcm = -0.5 * ((eps - 1.0) / eps) * q_total * q_total / radius;
    let born_cosmo = -0.5 * ((eps - 1.0) / (eps + 0.5)) * q_total * q_total / radius;

    let orders = [50, 110, 194, 302, 590];
    let mut prev_err_cpcm = f64::INFINITY;
    for &ng in &orders {
        let cfg_cpcm = PcmConfig {
            kind: PcmKind::Cpcm,
            solvent_name: "Water".into(),
            dielectric_eps: eps,
            vdw_scale,
            lebedev_points: ng,
        };
        let solver_cpcm = PcmSolver::build(&ion, &basis, cfg_cpcm).unwrap();
        let (e_cpcm, _, q_cpcm) = solver_cpcm
            .compute_energy_potential_and_charges(&p_zero)
            .unwrap();
        let q_sum_cpcm: f64 = q_cpcm.iter().sum();
        let expected_q_cpcm = -q_total * (eps - 1.0) / eps;
        let err_e = (e_cpcm - born_cpcm).abs();
        let err_q = (q_sum_cpcm - expected_q_cpcm).abs();
        println!(
            "Born CPCM ng={ng:3}: E={e_cpcm:.10} (err={err_e:.3e}), sum(q)={q_sum_cpcm:.8} (err={err_q:.3e})"
        );
        assert!(
            err_e < 5.0e-3,
            "CPCM Born energy error too large at ng={ng}: {err_e}"
        );
        assert!(
            err_q < 2.0e-2,
            "CPCM charge sum error too large at ng={ng}: {err_q}"
        );
        prev_err_cpcm = err_e;

        let cfg_cosmo = PcmConfig {
            kind: PcmKind::Cosmo,
            solvent_name: "Water".into(),
            dielectric_eps: eps,
            vdw_scale,
            lebedev_points: ng,
        };
        let solver_cosmo = PcmSolver::build(&ion, &basis, cfg_cosmo).unwrap();
        let (e_cosmo, _, q_cosmo) = solver_cosmo
            .compute_energy_potential_and_charges(&p_zero)
            .unwrap();
        let q_sum_cosmo: f64 = q_cosmo.iter().sum();
        let expected_q_cosmo = -q_total * (eps - 1.0) / (eps + 0.5);
        assert!(
            (e_cosmo - born_cosmo).abs() < 5.0e-3,
            "COSMO Born error at ng={ng}"
        );
        assert!(
            (q_sum_cosmo - expected_q_cosmo).abs() < 2.0e-2,
            "COSMO charge sum error at ng={ng}"
        );

        let cfg_ief = PcmConfig {
            kind: PcmKind::IefPcm,
            solvent_name: "Water".into(),
            dielectric_eps: eps,
            vdw_scale,
            lebedev_points: ng,
        };
        let solver_ief = PcmSolver::build(&ion, &basis, cfg_ief).unwrap();
        let (e_ief, _, q_ief) = solver_ief
            .compute_energy_potential_and_charges(&p_zero)
            .unwrap();
        let q_sum_ief: f64 = q_ief.iter().sum();
        println!(
            "Born IEF  ng={ng:3}: E={e_ief:.10} (diff from exact Born={:.3e}), sum(q)={q_sum_ief:.8}",
            (e_ief - born_cpcm).abs()
        );
        assert!(
            (e_ief - born_cpcm).abs() < 5.0e-3,
            "IEF-PCM Born error at ng={ng}"
        );
    }
    assert!(
        prev_err_cpcm < 5.0e-3,
        "final CPCM Born error at ng=590: {prev_err_cpcm}"
    );
}

#[test]
fn c3_vacuum_and_conductor_limits() {
    let ion = Molecule::new(
        "He",
        vec![atom_bohr("He", 0.0, 0.0, 0.0)],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap();
    let basis = load_builtin_basis("STO-3G", &ion, None).unwrap();
    let p_zero = vec![0.0_f64; basis.n_basis() * basis.n_basis()];

    // eps = 1.0 -> E_PCM = 0 and q = 0 for all models
    for kind in [PcmKind::Cpcm, PcmKind::Cosmo, PcmKind::IefPcm] {
        let solver = PcmSolver::build(
            &ion,
            &basis,
            PcmConfig {
                kind,
                solvent_name: "Vacuum".into(),
                dielectric_eps: 1.0,
                vdw_scale: 1.2,
                lebedev_points: 110,
            },
        )
        .unwrap();
        let (e, _, q) = solver
            .compute_energy_potential_and_charges(&p_zero)
            .unwrap();
        assert!(e.abs() < 1.0e-14, "{kind:?} eps=1 energy {e} != 0");
        assert!(
            q.iter().all(|v| v.abs() < 1.0e-14),
            "{kind:?} eps=1 charges != 0"
        );
    }

    // eps = +inf -> CPCM and COSMO are identical conductor limits
    let e_cpcm_inf = PcmSolver::build(
        &ion,
        &basis,
        PcmConfig {
            kind: PcmKind::Cpcm,
            solvent_name: "Conductor".into(),
            dielectric_eps: f64::INFINITY,
            vdw_scale: 1.2,
            lebedev_points: 194,
        },
    )
    .unwrap()
    .compute_energy_and_potential(&p_zero)
    .unwrap()
    .0;
    let e_cosmo_inf = PcmSolver::build(
        &ion,
        &basis,
        PcmConfig {
            kind: PcmKind::Cosmo,
            solvent_name: "Conductor".into(),
            dielectric_eps: f64::INFINITY,
            vdw_scale: 1.2,
            lebedev_points: 194,
        },
    )
    .unwrap()
    .compute_energy_and_potential(&p_zero)
    .unwrap()
    .0;
    assert!(
        (e_cpcm_inf - e_cosmo_inf).abs() < 1.0e-14,
        "conductor limit mismatch: CPCM={e_cpcm_inf} COSMO={e_cosmo_inf}"
    );
    assert!(e_cpcm_inf < 0.0, "solvation energy must be stabilizing");
}

#[test]
fn c3_invalid_config_rejected() {
    let ion = Molecule::new(
        "He",
        vec![atom_bohr("He", 0.0, 0.0, 0.0)],
        Charge(0),
        SpinMultiplicity(1),
    )
    .unwrap();
    let basis = load_builtin_basis("STO-3G", &ion, None).unwrap();
    for bad_eps in [0.0, -5.0, 0.5, f64::NAN, f64::NEG_INFINITY] {
        let err = PcmSolver::build(
            &ion,
            &basis,
            PcmConfig {
                dielectric_eps: bad_eps,
                ..PcmConfig::default()
            },
        );
        assert!(err.is_err(), "expected error for eps={bad_eps}");
    }
    let err = PcmSolver::build(
        &ion,
        &basis,
        PcmConfig {
            vdw_scale: 0.0,
            ..PcmConfig::default()
        },
    );
    assert!(err.is_err(), "expected error for vdw_scale=0.0");
}

#[test]
fn c4_translation_and_rotation_invariance() {
    let h2o = water_mol();
    let h2o_t = translate_mol(&h2o, [3.7, -2.1, 5.4]);
    let c = 0.6_f64.cos();
    let s = 0.6_f64.sin();
    let rot_z = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let h2o_r = rotate_mol(&h2o, rot_z);

    let cfg = PcmConfig {
        kind: PcmKind::Cpcm,
        solvent_name: "Water".into(),
        dielectric_eps: 78.3553,
        vdw_scale: 1.2,
        lebedev_points: 194,
    };

    let b0 = load_builtin_basis("STO-3G", &h2o, None).unwrap();
    let bt = load_builtin_basis("STO-3G", &h2o_t, None).unwrap();
    let br = load_builtin_basis("STO-3G", &h2o_r, None).unwrap();

    // Nuclear-only potential check isolates cavity invariance cleanly
    let p0 = vec![0.0_f64; b0.n_basis() * b0.n_basis()];
    let s0 = PcmSolver::build(&h2o, &b0, cfg.clone()).unwrap();
    let st = PcmSolver::build(&h2o_t, &bt, cfg.clone()).unwrap();
    let sr = PcmSolver::build(&h2o_r, &br, cfg).unwrap();

    let e0 = s0.compute_energy_and_potential(&p0).unwrap().0;
    let et = st.compute_energy_and_potential(&p0).unwrap().0;
    let er = sr.compute_energy_and_potential(&p0).unwrap().0;

    let trans_diff = (e0 - et).abs();
    let rot_diff = (e0 - er).abs();
    println!(
        "SwiG translation diff = {trans_diff:.3e} Eh, rotation diff = {rot_diff:.3e} Eh (area0={:.6}, areaR={:.6})",
        s0.surface_area_bohr2, sr.surface_area_bohr2
    );
    assert!(
        trans_diff < 1.0e-10,
        "translation invariance broken: {trans_diff}"
    );
    // Lebedev grids are not strictly rotation-invariant; SwiG smooths this well below 1 mEh
    assert!(
        rot_diff < 1.0e-2,
        "SwiG rotation dependence unexpectedly large: {rot_diff}"
    );
}

#[test]
fn c5_tessellation_convergence_water_formamide_benzene() {
    let orders = [50, 110, 194, 302];
    for mol in [water_mol(), formamide_mol(), benzene_mol()] {
        let basis = load_builtin_basis("STO-3G", &mol, None).unwrap();
        let p_zero = vec![0.0_f64; basis.n_basis() * basis.n_basis()];
        let mut areas = Vec::new();
        for &ng in &orders {
            let solver = PcmSolver::build(
                &mol,
                &basis,
                PcmConfig {
                    kind: PcmKind::Cpcm,
                    solvent_name: "Water".into(),
                    dielectric_eps: 78.3553,
                    vdw_scale: 1.2,
                    lebedev_points: ng,
                },
            )
            .unwrap();
            let (e_nuc_pcm, _, _) = solver
                .compute_energy_potential_and_charges(&p_zero)
                .unwrap();
            areas.push(solver.surface_area_bohr2);
            println!(
                "C5 {:6} ng={ng:3}: n_tess={:4} area={:10.4} bohr^2 E_nuc_pcm={e_nuc_pcm:.8} Eh",
                mol.name, solver.n_tesserae, solver.surface_area_bohr2
            );
        }
        let rel_spread = (areas.last().unwrap() - areas[0]).abs() / areas.last().unwrap();
        assert!(
            rel_spread < 0.05,
            "{} surface area spread too large across ng: {rel_spread:.4}",
            mol.name
        );
    }
}
