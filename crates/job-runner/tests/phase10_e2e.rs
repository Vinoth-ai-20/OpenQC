use compute_backend::CpuReferenceBackend;
use input_parser::parse_gjf;
use job_runner::execute_deck;

#[test]
fn phase10_ccsd_t_water_sto3g_e2e() {
    let gjf = "\
#P CCSD(T)/STO-3G

H2O CCSD(T) E2E

0 1
O    0.000000000000    0.000000000000    0.117297420569
H    0.000000000000    0.757199671081   -0.469168514187
H    0.000000000000   -0.757199671081   -0.469168514187

";
    let deck = parse_gjf(gjf).expect("CCSD(T) deck parse");
    let backend = CpuReferenceBackend::detect();
    let res = execute_deck(&deck, &backend, None, &mut |_| {}).expect("CCSD(T) E2E execution");
    assert!(
        (res.total_energy_ha - (-75.012521926932)).abs() < 1.0e-7,
        "unexpected CCSD(T) energy: {}",
        res.total_energy_ha
    );
    assert!(res.log_text.contains("CCSD(T)"));
    assert!(res.log_text.contains("Normal termination of OpenQC"));
}

#[test]
fn water_b3lyp_nmr_runs_giao_and_meta_gga_returns_unsupported() {
    let gjf = "\
#P B3LYP/6-31G(d) NMR Int=Grid=UltraFine

H2O B3LYP GIAO NMR E2E

0 1
O    0.000000    0.000000    0.117300
H    0.000000    0.757200   -0.469200
H    0.000000   -0.757200   -0.469200

";
    let deck = parse_gjf(gjf).expect("B3LYP NMR deck parse");
    let backend = CpuReferenceBackend::detect();
    let res = execute_deck(&deck, &backend, None, &mut |_| {}).expect("B3LYP GIAO NMR execution");
    assert_eq!(res.json_payload["nmr"]["is_giao"], serde_json::json!(true));
    assert!(res.log_text.contains("HF GIAO"));

    for method in ["TPSS", "M06-2X", "wB97X-D"] {
        let g = format!(
            "#P {method}/STO-3G NMR\n\nguard\n\n0 1\nO 0 0 0.1173\nH 0 0.7572 -0.4692\nH 0 -0.7572 -0.4692\n\n"
        );
        let d = parse_gjf(&g).expect("meta-GGA/RSH NMR parse");
        let Err(err) = execute_deck(&d, &backend, None, &mut |_| {}) else {
            panic!("{method} NMR must return UnsupportedFeature");
        };
        assert!(matches!(
            err,
            quantum_types::EngineError::UnsupportedFeature(_)
        ));
    }
}

#[test]
fn hf_nmr_giao_keyword_prints_common_gauge_origin_and_experimental_banner() {
    let gjf = "\
#P HF/STO-3G NMR=GIAO

H2O HF NMR

0 1
O    0.000000    0.000000    0.117300
H    0.000000    0.757200   -0.469200
H    0.000000   -0.757200   -0.469200

";
    let deck = parse_gjf(gjf).expect("HF NMR deck parse");
    let backend = CpuReferenceBackend::detect();
    let res = execute_deck(&deck, &backend, None, &mut |_| {}).expect("HF NMR execution");
    assert!(res.log_text.contains("EXPERIMENTAL:"));
    assert!(res.log_text.contains("HF GIAO"));
    assert!(res.log_text.contains("pending external PySCF validation"));
    assert!(!res.log_text.contains("SCF GIAO/Gauge-Invariant"));
}

#[test]
fn phase10_meta_gga_nbo_chelpg_smd_e2e() {
    let gjf = "\
#P M06-2X/STO-3G Pop=(CHELPG,NBO) SCRF=(SMD,Solvent=Water) Int=Grid=Medium

H2O M06-2X NBO CHELPG SMD

0 1
O    0.000000    0.000000    0.117300
H    0.000000    0.757200   -0.469200
H    0.000000   -0.757200   -0.469200

";
    let deck = parse_gjf(gjf).expect("M06-2X property deck parse");
    let backend = CpuReferenceBackend::detect();
    let res = execute_deck(&deck, &backend, None, &mut |_| {}).expect("M06-2X SMD/NBO/CHELPG E2E");
    assert!(
        res.json_payload.get("smd_cds").is_some(),
        "missing smd_cds in JSON"
    );
    assert!(res.json_payload.get("nbo").is_some(), "missing nbo in JSON");
    let esp_q = res.json_payload["esp_charges"]["atomic_charges"]
        .as_array()
        .expect("esp_charges.atomic_charges array");
    assert_eq!(esp_q.len(), 3);
    let q_sum: f64 = esp_q.iter().filter_map(|v| v.as_f64()).sum();
    assert!(
        q_sum.abs() < 1.0e-6,
        "CHELPG charge sum should vanish: {q_sum}"
    );
    assert!(
        res.log_text
            .contains("NBO-style in-house population analysis; not output of the NBO program")
    );
    assert!(res.log_text.contains("CHELPG"));
}

#[test]
fn phase10_ecp_scan_and_raman_anharmonic_e2e() {
    let backend = CpuReferenceBackend::detect();

    // 1. HI with LANL2DZ ECP on Iodine
    let gjf_hi = "\
#P HF/LANL2DZ

HI ECP test

0 1
H    0.000000    0.000000    0.000000
I    0.000000    0.000000    1.609000

";
    let deck_hi = parse_gjf(gjf_hi).expect("HI LANL2DZ parse");
    let res_hi = execute_deck(&deck_hi, &backend, None, &mut |_| {}).expect("HI LANL2DZ E2E");
    assert!(res_hi.total_energy_ha.is_finite() && res_hi.total_energy_ha < -10.0);

    // 2. Relaxed Scan on H2 bond (atoms 1-2, 3 steps of +0.08 Angstrom)
    let gjf_scan = "\
#P HF/STO-3G Scan

H2 bond scan

0 1
H    0.000000    0.000000    0.000000
H    0.000000    0.000000    0.740000

B 1 2 S 3 0.08

";
    let deck_scan = parse_gjf(gjf_scan).expect("H2 Scan parse");
    let res_scan = execute_deck(&deck_scan, &backend, None, &mut |_| {}).expect("H2 Scan E2E");
    let pts = res_scan.json_payload["scan"]["points"]
        .as_array()
        .expect("scan.points array");
    assert_eq!(pts.len(), 4);

    // 3. Raman + Anharmonic VPT2 on H2
    let gjf_ram = "\
#P HF/STO-3G Freq=(Raman,Anharmonic)

H2 Raman VPT2

0 1
H    0.000000    0.000000    0.000000
H    0.000000    0.000000    0.740000

";
    let deck_ram = parse_gjf(gjf_ram).expect("H2 Raman/Anharmonic parse");
    let res_ram = execute_deck(&deck_ram, &backend, None, &mut |_| {}).expect("H2 Raman/VPT2 E2E");
    let ram_modes = res_ram.json_payload["raman"]["modes"]
        .as_array()
        .expect("raman.modes array");
    assert!(!ram_modes.is_empty());
    assert!(res_ram.json_payload.get("anharmonic").is_some());
}
