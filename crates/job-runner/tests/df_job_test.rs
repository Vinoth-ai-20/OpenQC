use compute_backend::CpuReferenceBackend;
use input_parser::parse_gjf;
use job_runner::execute_deck;

const WATER_COORDS: &str = "\n0 1\nO 0.000000 0.000000 0.117300\nH 0.000000 0.757200 -0.469200\nH 0.000000 -0.757200 -0.469200\n\n";

#[test]
fn df_keywords_run_and_match_conventional_energies() {
    let backend = CpuReferenceBackend::detect();

    let run = |route: &str| {
        let gjf = format!("{route}\n\ntest\n{WATER_COORDS}");
        let deck = parse_gjf(&gjf).expect("parse gjf");
        execute_deck(&deck, &backend, None, &mut |_| {}).expect("execute deck")
    };

    let rhf = run("#P RHF/def2-SVP 5D 7F");
    let rhf_ri = run("#P RHF/def2-SVP RI-JK 5D 7F");
    assert!((rhf_ri.total_energy_ha - rhf.total_energy_ha).abs() < 1.0e-4);
    assert!(!rhf_ri.log_text.contains("EXPERIMENTAL:"));

    let pbe = run("#P PBE/def2-SVP Int=Grid=Fine 5D 7F");
    let pbe_ri = run("#P PBE/def2-SVP RI-J Int=Grid=Fine 5D 7F");
    assert!((pbe_ri.total_energy_ha - pbe.total_energy_ha).abs() < 1.0e-4);

    let b3 = run("#P B3LYP/def2-SVP Int=Grid=Fine 5D 7F");
    let b3_ri = run("#P B3LYP/def2-SVP RI-JK Int=Grid=Fine 5D 7F");
    assert!((b3_ri.total_energy_ha - b3.total_energy_ha).abs() < 1.0e-4);

    let mp2 = run("#P MP2/def2-SVP 5D 7F");
    let mp2_ri = run("#P MP2/def2-SVP RI-MP2 5D 7F");
    assert!((mp2_ri.total_energy_ha - mp2.total_energy_ha).abs() < 2.0e-4);
    assert!(mp2_ri.json_payload["density_fitting"]["aux_basis"] == "def2-SVP-RIFIT");
}

#[test]
fn df_guards_reject_unsupported_combinations() {
    let backend = CpuReferenceBackend::detect();
    for bad in [
        "#P RHF/def2-SVP RI-JK Force 5D 7F",
        "#P RHF/def2-SVP RI-JK Opt 5D 7F",
        "#P RHF/def2-SVP RI-JK Freq 5D 7F",
        "#P B3LYP/def2-SVP RI-J 5D 7F",
        "#P B3LYP/def2-SVP RI-JK NMR 5D 7F",
        "#P wB97X-D/def2-SVP RI-JK 5D 7F",
        "#P RHF/def2-SVP RI-J 5D 7F",
    ] {
        let gjf = format!("{bad}\n\ntest\n{WATER_COORDS}");
        let deck = parse_gjf(&gjf).expect("parse gjf");
        match execute_deck(&deck, &backend, None, &mut |_| {}) {
            Err(quantum_types::EngineError::UnsupportedFeature(_)) => {}
            Err(other) => panic!("expected UnsupportedFeature for '{bad}', got {other:?}"),
            Ok(_) => panic!("expected UnsupportedFeature for '{bad}', got Ok"),
        }
    }
}
