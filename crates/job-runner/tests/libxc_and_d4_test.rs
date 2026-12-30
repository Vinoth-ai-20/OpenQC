//! Job-level integration tests for runtime `libxc` XC functionals and `dftd4` (D4) dispersion.
//! Live tests skip cleanly when `OPENQC_LIBXC_LIB` / `OPENQC_DFTD4_LIB` are not installed.

use compute_backend::CpuReferenceBackend;
use input_parser::parse_gjf;
use job_runner::execute_deck;
use quantum_types::EngineError;

const WATER_COORDS: &str = "\
0 1
O  0.000000  0.000000  0.117300
H  0.000000  0.757200 -0.469200
H  0.000000 -0.757200 -0.469200
";

fn run_gjf(gjf: &str) -> quantum_types::Result<job_runner::ExecutedJob> {
    let deck = parse_gjf(gjf)?;
    let backend = CpuReferenceBackend::detect();
    execute_deck(&deck, &backend, None, &mut |_| {})
}

#[test]
fn libxc_water_total_energy_matches_builtins_and_aliases_converge() {
    let Some(info) = dft_core::probe_libxc() else {
        eprintln!("skipping live libxc job test: library not found");
        return;
    };
    eprintln!(
        "live libxc job test using libxc {} ({})",
        info.version, info.path
    );

    let pairs = [
        ("PBE", "libxc:gga_x_pbe+gga_c_pbe", 1.0e-9),
        ("BLYP", "libxc:gga_x_b88+gga_c_lyp", 1.0e-9),
        ("B3LYP", "libxc:hyb_gga_xc_b3lyp", 1.0e-9),
        ("PBE0", "libxc:hyb_gga_xc_pbeh", 1.0e-9),
        ("M06-2X", "libxc:hyb_mgga_x_m06_2x+mgga_c_m06_2x", 1.0e-9),
        // TPSS built-in uses published rounded mu=0.21951 (~3.8e-6 Eh vs libxc's 0.2195149727645171).
        ("TPSS", "libxc:mgga_x_tpss+mgga_c_tpss", 1.0e-5),
    ];

    for (builtin, lx, tol) in pairs {
        let g_b =
            format!("#P {builtin}/STO-3G Int=Grid=UltraFine SCF=Tight\n\nb\n\n{WATER_COORDS}\n");
        let g_l = format!("#P {lx}/STO-3G Int=Grid=UltraFine SCF=Tight\n\nl\n\n{WATER_COORDS}\n");
        let rb = run_gjf(&g_b).unwrap_or_else(|e| panic!("{builtin} failed: {e}"));
        let rl = run_gjf(&g_l).unwrap_or_else(|e| panic!("{lx} failed: {e}"));
        let diff = (rb.total_energy_ha - rl.total_energy_ha).abs();
        eprintln!(
            "  {builtin:8}: builtin={:.12} libxc={:.12} |diff|={diff:.3e}",
            rb.total_energy_ha, rl.total_energy_ha
        );
        assert!(
            diff < tol,
            "{builtin} vs {lx} mismatch: {diff:.3e} >= {tol:.1e}"
        );
        assert!(rl.log_text.contains("XC backend: libxc"));
        assert_eq!(rl.json_payload["libxc_functional"].as_str(), Some(lx));
    }

    for alias in ["SCAN", "r2SCAN", "CAM-B3LYP", "wB97X", "revPBE", "M06-L"] {
        let g = format!("#P {alias}/def2-SVP Int=Grid=Fine\n\n{alias}\n\n{WATER_COORDS}\n");
        let r = run_gjf(&g).unwrap_or_else(|e| panic!("alias {alias} failed: {e}"));
        assert!(
            r.total_energy_ha.is_finite(),
            "alias {alias} non-finite energy"
        );
        assert!(r.log_text.contains("XC backend: libxc"));
        eprintln!("  alias {alias:10}: E = {:.10} Eh", r.total_energy_ha);
    }

    // Guards: Force and NMR must return UnsupportedFeature cleanly for libxc.
    let g_force = format!("#P r2SCAN/STO-3G Force\n\nf\n\n{WATER_COORDS}\n");
    assert!(matches!(
        run_gjf(&g_force),
        Err(EngineError::UnsupportedFeature(_))
    ));
    let g_nmr = format!("#P r2SCAN/STO-3G NMR\n\nn\n\n{WATER_COORDS}\n");
    assert!(matches!(
        run_gjf(&g_nmr),
        Err(EngineError::UnsupportedFeature(_))
    ));
}

#[test]
fn d4_job_energy_gradient_charge_ghost_and_guards() {
    let Some(info) = dispersion::probe_dftd4() else {
        eprintln!("skipping live D4 job test: library not found");
        return;
    };
    eprintln!(
        "live D4 job test using dftd4 {} ({})",
        info.version, info.path
    );

    let plain = run_gjf(&format!("#P B3LYP/STO-3G\n\np\n\n{WATER_COORDS}\n")).unwrap();
    let d4 = run_gjf(&format!(
        "#P B3LYP/STO-3G EmpiricalDispersion=D4\n\nd4\n\n{WATER_COORDS}\n"
    ))
    .unwrap();
    let d4_2b = run_gjf(&format!(
        "#P B3LYP/STO-3G EmpiricalDispersion=D4(2B)\n\nd42b\n\n{WATER_COORDS}\n"
    ))
    .unwrap();

    let e_d4 = d4.total_energy_ha - plain.total_energy_ha;
    let e_d4_logged = d4.json_payload["dispersion_energy_ha"].as_f64().unwrap();
    assert!((e_d4 - e_d4_logged).abs() < 1.0e-12);
    assert!(
        e_d4 < 0.0,
        "D4 dispersion energy should be negative, got {e_d4}"
    );
    assert!(d4.log_text.contains("Empirical dispersion: D4"));
    assert_eq!(d4.json_payload["dispersion_method"].as_str(), Some("D4"));
    assert_eq!(d4.json_payload["dispersion_atm"].as_bool(), Some(true));
    assert_eq!(d4_2b.json_payload["dispersion_atm"].as_bool(), Some(false));
    eprintln!(
        "  H2O B3LYP: E(D4)={e_d4:.12} Eh, E(D4-2B)={:.12} Eh",
        d4_2b.json_payload["dispersion_energy_ha"].as_f64().unwrap()
    );

    // Force: verify D4 adds dispersion gradient directly to SCF gradient.
    let fp = run_gjf(&format!("#P B3LYP/STO-3G Force\n\nfp\n\n{WATER_COORDS}\n")).unwrap();
    let fd = run_gjf(&format!(
        "#P B3LYP/STO-3G Force EmpiricalDispersion=D4\n\nfd\n\n{WATER_COORDS}\n"
    ))
    .unwrap();
    let gp = fp.json_payload["gradient"]["gradient_ha_per_bohr"]
        .as_array()
        .unwrap();
    let gd = fd.json_payload["gradient"]["gradient_ha_per_bohr"]
        .as_array()
        .unwrap();
    let g_d4 = fd.json_payload["dispersion_gradient_ha_per_bohr"]
        .as_array()
        .unwrap();
    for a in 0..3 {
        for c in 0..3 {
            let diff = (gd[a][c].as_f64().unwrap() - gp[a][c].as_f64().unwrap())
                - g_d4[a][c].as_f64().unwrap();
            assert!(
                diff.abs() < 1.0e-11,
                "D4 gradient wiring mismatch [{a}][{c}]: {diff:.3e}"
            );
        }
    }

    // Non-zero charge (H3O+): verifies molecular charge propagates to dftd4.
    let h3o = "\
1 1
O  0.000000  0.000000  0.068000
H  0.000000  0.935000 -0.272000
H  0.809734 -0.467500 -0.272000
H -0.809734 -0.467500 -0.272000
";
    let h3o_d4 = run_gjf(&format!(
        "#P PBE/STO-3G EmpiricalDispersion=D4\n\nh3o\n\n{h3o}\n"
    ))
    .unwrap();
    assert!(
        h3o_d4.json_payload["dispersion_energy_ha"]
            .as_f64()
            .unwrap()
            < 0.0
    );

    // Unsupported functional for D4 returns clear UnsupportedFeature.
    let bad = run_gjf(&format!(
        "#P SVWN5/STO-3G EmpiricalDispersion=D4\n\nbad\n\n{WATER_COORDS}\n"
    ));
    assert!(matches!(bad, Err(EngineError::UnsupportedFeature(_))));
}
