//! Integration tests for numerical PCM solvation gradients (Part C2).

use compute_backend::CpuReferenceBackend;
use input_parser::parse_gjf;
use job_runner::execute_deck;

fn water_gjf(extra: &str) -> String {
    format!(
        "#P RHF/STO-3G {extra}\n\nwater_solv\n\n0 1\n\
         O 0.000000000000 0.000000000000 0.117297420569\n\
         H 0.000000000000 0.757199671081 -0.469168514187\n\
         H 0.000000000000 -0.757199671081 -0.469168514187\n\n"
    )
}

#[test]
fn c2_water_cpcm_opt_force_sum_and_freq() {
    let backend = CpuReferenceBackend::default();

    // 1. Force sum rule check
    let deck_f = parse_gjf(&water_gjf("Force SCRF=(CPCM,Solvent=Water)")).unwrap();
    let res_f = execute_deck(&deck_f, &backend, None, &mut |_| {}).unwrap();
    let grad = res_f.gradient_au.expect("solvated gradient");
    let mut sum = [0.0_f64; 3];
    for g in &grad {
        for q in 0..3 {
            sum[q] += g[q];
        }
    }
    let sum_norm = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
    println!("Solvated Force sum = {sum:?} (norm={sum_norm:.3e} Eh/bohr)");
    assert!(
        sum_norm < 1.0e-6,
        "translational sum of forces too large: {sum_norm:.3e}"
    );
    assert!(
        res_f.log_text.contains("numerical solvation gradient"),
        "missing numerical solvation gradient log line"
    );

    // 2. Gas-phase vs water-solvated Opt comparison
    let deck_opt_gas = parse_gjf(&water_gjf("Opt")).unwrap();
    let deck_opt_aq = parse_gjf(&water_gjf("Opt SCRF=(CPCM,Solvent=Water)")).unwrap();
    let res_gas = execute_deck(&deck_opt_gas, &backend, None, &mut |_| {}).unwrap();
    let res_aq = execute_deck(&deck_opt_aq, &backend, None, &mut |_| {}).unwrap();
    assert!(
        res_aq.total_energy_ha < res_gas.total_energy_ha,
        "solvated Opt energy should be lower than gas phase"
    );
    let mut max_shift = 0.0_f64;
    for (ag, aa) in res_gas
        .final_molecule
        .atoms
        .iter()
        .zip(res_aq.final_molecule.atoms.iter())
    {
        for q in 0..3 {
            max_shift = max_shift.max((ag.position_bohr.0[q] - aa.position_bohr.0[q]).abs());
        }
    }
    println!(
        "Opt E(gas)={:.10}, E(aq)={:.10}, max coord shift={max_shift:.6} Bohr",
        res_gas.total_energy_ha, res_aq.total_energy_ha
    );
    assert!(
        max_shift > 1.0e-5,
        "expected small geometry shift in solvent vs gas phase"
    );

    // 3. Freq on converged solvated geometry produces 3 real modes
    let mut deck_freq = parse_gjf(&water_gjf("Freq SCRF=(CPCM,Solvent=Water)")).unwrap();
    deck_freq.molecule = res_aq.final_molecule.clone();
    let res_freq = execute_deck(&deck_freq, &backend, None, &mut |_| {}).unwrap();
    let modes = res_freq.json_payload["modes"]
        .as_array()
        .expect("modes array in Freq results.json");
    assert_eq!(modes.len(), 3, "expected 3 vibrational modes for H2O");
    for (i, m) in modes.iter().enumerate() {
        let f = m["frequency_cm1"].as_f64().expect("frequency_cm1");
        println!("Solvated H2O mode {i}: {f:.2} cm^-1");
        assert!(f > 0.0, "expected real frequency for mode {i}, got {f}");
    }
}
