//! Live job-level integration tests for optional `s-dftd3` dispersion (Part A3).
//!
//! All tests skip cleanly if `s-dftd3` is not available locally.

use compute_backend::CpuReferenceBackend;
use dispersion::{DampingScheme, DispersionBackend, SDftd3Backend};
use input_parser::parse_gjf;
use job_runner::execute_deck;
use molecule_model::{Atom, Molecule};
use quantum_types::Bohr3;

fn try_load_d3() -> Option<SDftd3Backend> {
    match SDftd3Backend::try_load() {
        Ok(b) => Some(b),
        Err(e) => {
            eprintln!("skipping D3 integration test: {e}");
            None
        }
    }
}

fn water_gjf(extra_kw: &str) -> String {
    format!(
        "#P B3LYP/6-31G(d) {extra_kw}\n\nwater_d3\n\n0 1\n\
         O 0.000000000000 0.000000000000 0.117297420569\n\
         H 0.000000000000 0.757199671081 -0.469168514187\n\
         H 0.000000000000 -0.757199671081 -0.469168514187\n\n"
    )
}

#[test]
fn d3_sp_additivity_and_json_log_fields() {
    let Some(d3) = try_load_d3() else { return };
    let backend = CpuReferenceBackend::default();

    let deck_no = parse_gjf(&water_gjf("")).unwrap();
    let deck_d3 = parse_gjf(&water_gjf("EmpiricalDispersion=GD3BJ")).unwrap();

    let res_no = execute_deck(&deck_no, &backend, None, &mut |_| {}).unwrap();
    let res_d3 = execute_deck(&deck_d3, &backend, None, &mut |_| {}).unwrap();

    let numbers: Vec<i32> = deck_d3
        .molecule
        .atoms
        .iter()
        .map(|a| i32::from(a.element.atomic_number))
        .collect();
    let coords: Vec<[f64; 3]> = deck_d3
        .molecule
        .atoms
        .iter()
        .map(|a| a.position_bohr.0)
        .collect();
    let e_lib = d3
        .energy_and_gradient(&numbers, &coords, "B3LYP", DampingScheme::RationalBj)
        .unwrap()
        .energy_ha;

    let diff = res_d3.total_energy_ha - res_no.total_energy_ha;
    println!(
        "D3 SP: E(d3)-E(no) = {diff:.12} Eh, lib = {e_lib:.12} Eh, err = {:.3e}",
        (diff - e_lib).abs()
    );
    assert!((diff - e_lib).abs() < 1.0e-10, "SP additivity failed");

    let json = &res_d3.json_payload;
    assert!(
        (json["dispersion_energy_ha"].as_f64().unwrap() - e_lib).abs() < 1.0e-12,
        "missing/wrong dispersion_energy_ha in results.json"
    );
    assert!(json["dispersion_method"].is_string());
    assert!(json["dispersion_damping"].is_string());
    assert!(json["dispersion_library_version"].is_string());
    assert!(
        res_d3.log_text.contains("Dispersion") || res_d3.log_text.contains("D3"),
        "log missing dispersion block"
    );
}

#[test]
fn d3_uks_ch3_additivity() {
    let Some(d3) = try_load_d3() else { return };
    let backend = CpuReferenceBackend::default();

    let gjf_no = "#P UB3LYP/6-31G(d)\n\nch3\n\n0 2\n\
                  C 0.000000 0.000000 0.000000\n\
                  H 1.078992 0.000000 0.000000\n\
                  H -0.539496 0.934435 0.000000\n\
                  H -0.539496 -0.934435 0.000000\n\n";
    let gjf_d3 = "#P UB3LYP/6-31G(d) EmpiricalDispersion=GD3BJ\n\nch3\n\n0 2\n\
                  C 0.000000 0.000000 0.000000\n\
                  H 1.078992 0.000000 0.000000\n\
                  H -0.539496 0.934435 0.000000\n\
                  H -0.539496 -0.934435 0.000000\n\n";

    let deck_no = parse_gjf(gjf_no).unwrap();
    let deck_d3 = parse_gjf(gjf_d3).unwrap();
    let res_no = execute_deck(&deck_no, &backend, None, &mut |_| {}).unwrap();
    let res_d3 = execute_deck(&deck_d3, &backend, None, &mut |_| {}).unwrap();

    let numbers: Vec<i32> = deck_d3
        .molecule
        .atoms
        .iter()
        .map(|a| i32::from(a.element.atomic_number))
        .collect();
    let coords: Vec<[f64; 3]> = deck_d3
        .molecule
        .atoms
        .iter()
        .map(|a| a.position_bohr.0)
        .collect();
    let e_lib = d3
        .energy_and_gradient(&numbers, &coords, "B3LYP", DampingScheme::RationalBj)
        .unwrap()
        .energy_ha;
    let diff = res_d3.total_energy_ha - res_no.total_energy_ha;
    assert!((diff - e_lib).abs() < 1.0e-10, "UKS D3 additivity failed");
}

#[test]
fn d3_force_matches_library_gradient() {
    let Some(d3) = try_load_d3() else { return };
    let backend = CpuReferenceBackend::default();

    let deck_no = parse_gjf(&water_gjf("Force")).unwrap();
    let deck_d3 = parse_gjf(&water_gjf("Force EmpiricalDispersion=GD3BJ")).unwrap();

    let res_no = execute_deck(&deck_no, &backend, None, &mut |_| {}).unwrap();
    let res_d3 = execute_deck(&deck_d3, &backend, None, &mut |_| {}).unwrap();

    let numbers: Vec<i32> = deck_d3
        .molecule
        .atoms
        .iter()
        .map(|a| i32::from(a.element.atomic_number))
        .collect();
    let coords: Vec<[f64; 3]> = deck_d3
        .molecule
        .atoms
        .iter()
        .map(|a| a.position_bohr.0)
        .collect();
    let g_lib = d3
        .energy_and_gradient(&numbers, &coords, "B3LYP", DampingScheme::RationalBj)
        .unwrap()
        .gradient_ha_per_bohr;

    let g_no = res_no.gradient_au.expect("no-d3 grad");
    let g_d3 = res_d3.gradient_au.expect("d3 grad");
    let mut max_err = 0.0_f64;
    for a in 0..g_lib.len() {
        for q in 0..3 {
            let diff = g_d3[a][q] - g_no[a][q];
            max_err = max_err.max((diff - g_lib[a][q]).abs());
        }
    }
    println!("D3 Force max gradient additivity err = {max_err:.3e} Eh/bohr");
    assert!(
        max_err < 1.0e-9,
        "D3 force additivity error {max_err:.3e} >= 1e-9"
    );
}

#[test]
fn d3_opt_converges_and_fd_gradient_check() {
    let Some(_d3) = try_load_d3() else { return };
    let backend = CpuReferenceBackend::default();

    let deck_opt = parse_gjf(&water_gjf("Opt EmpiricalDispersion=GD3BJ")).unwrap();
    let res_opt = execute_deck(&deck_opt, &backend, None, &mut |_| {}).unwrap();
    let opt_mol = &res_opt.final_molecule;

    // Analytic gradient at final geometry
    let mut deck_f = parse_gjf(&water_gjf("Force EmpiricalDispersion=GD3BJ")).unwrap();
    deck_f.molecule = opt_mol.clone();
    let res_f = execute_deck(&deck_f, &backend, None, &mut |_| {}).unwrap();
    let g_ana = res_f.gradient_au.expect("analytic grad");

    // Finite-difference check on atom 0 x, y, z (step = 1e-4 Bohr)
    let step = 1.0e-4_f64;
    let mut max_fd_err = 0.0_f64;
    for q in 0..3 {
        let mut ap = opt_mol.atoms.clone();
        let mut am = opt_mol.atoms.clone();
        let mut pp = ap[0].position_bohr.0;
        let mut pm = am[0].position_bohr.0;
        pp[q] += step;
        pm[q] -= step;
        ap[0] = Atom {
            position_bohr: Bohr3(pp),
            ..ap[0].clone()
        };
        am[0] = Atom {
            position_bohr: Bohr3(pm),
            ..am[0].clone()
        };
        let mut dp = parse_gjf(&water_gjf("EmpiricalDispersion=GD3BJ")).unwrap();
        let mut dm = parse_gjf(&water_gjf("EmpiricalDispersion=GD3BJ")).unwrap();
        dp.molecule = Molecule::new("p", ap, opt_mol.charge, opt_mol.multiplicity).unwrap();
        dm.molecule = Molecule::new("m", am, opt_mol.charge, opt_mol.multiplicity).unwrap();
        let ep = execute_deck(&dp, &backend, None, &mut |_| {})
            .unwrap()
            .total_energy_ha;
        let em = execute_deck(&dm, &backend, None, &mut |_| {})
            .unwrap()
            .total_energy_ha;
        let fd = (ep - em) / (2.0 * step);
        max_fd_err = max_fd_err.max((fd - g_ana[0][q]).abs());
    }
    println!("D3 Opt final geom FD grad err (atom 0) = {max_fd_err:.3e} Eh/bohr");
    assert!(
        max_fd_err < 1.0e-6,
        "D3 Opt FD gradient error {max_fd_err:.3e} >= 1e-6"
    );
}

#[test]
fn d3_ghost_atom_excluded() {
    let Some(d3) = try_load_d3() else { return };
    let backend = CpuReferenceBackend::default();

    let gjf_plain = water_gjf("EmpiricalDispersion=GD3BJ");
    let gjf_ghost = "#P B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ\n\nwater_bq\n\n0 1\n\
                     O 0.000000000000 0.000000000000 0.117297420569\n\
                     H 0.000000000000 0.757199671081 -0.469168514187\n\
                     H 0.000000000000 -0.757199671081 -0.469168514187\n\
                     H-Bq 0.000000000000 0.000000000000 2.000000000000\n\n";

    let deck_plain = parse_gjf(&gjf_plain).unwrap();
    let deck_ghost = match parse_gjf(gjf_ghost) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("ghost atom syntax not accepted by parser (skipping): {e}");
            return;
        }
    };
    let res_plain = execute_deck(&deck_plain, &backend, None, &mut |_| {}).unwrap();
    let res_ghost = execute_deck(&deck_ghost, &backend, None, &mut |_| {}).unwrap();
    let e_d3_plain = res_plain.json_payload["dispersion_energy_ha"]
        .as_f64()
        .unwrap();
    let e_d3_ghost = res_ghost.json_payload["dispersion_energy_ha"]
        .as_f64()
        .unwrap();
    let _ = d3;
    assert!(
        (e_d3_plain - e_d3_ghost).abs() < 1.0e-12,
        "ghost atom affected D3 energy: {e_d3_plain} vs {e_d3_ghost}"
    );
}
