//! Integration tests for `--runtime-probe`, `OPENQC_FTZ`, `OPENQC_RHO_CUTOFF`, and `OPENQC_XC_STATS`.

use std::fs;
use std::path::PathBuf;
use std::process::Command;

use serde_json::Value;

fn openqc_bin() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_openqc"))
}

fn run_sp(gjf_content: &str, name: &str, envs: &[(&str, &str)]) -> (f64, Value) {
    let dir = std::env::temp_dir().join(format!("openqc-diag-test-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");
    let gjf = dir.join("job.gjf");
    let log = dir.join("job.log");
    let timings = dir.join("timings.json");
    fs::write(&gjf, gjf_content).expect("write gjf");

    let mut cmd = Command::new(openqc_bin());
    cmd.args([
        "run",
        gjf.to_str().unwrap(),
        "--backend",
        "cpu",
        "--log",
        log.to_str().unwrap(),
        "--timings-json",
        timings.to_str().unwrap(),
        "--json",
    ]);
    for &(k, v) in envs {
        cmd.env(k, v);
    }
    let out = cmd.output().expect("run openqc");
    assert!(
        out.status.success(),
        "openqc failed for {name}: stderr={}",
        String::from_utf8_lossy(&out.stderr)
    );
    let payload: Value = serde_json::from_slice(&out.stdout).expect("parse json stdout");
    let energy = payload["energy_ha"]
        .as_f64()
        .or_else(|| payload["final_energy_ha"].as_f64())
        .or_else(|| payload["scf_energy_ha"].as_f64())
        .or_else(|| payload["total_energy_ha"].as_f64())
        .unwrap_or_else(|| panic!("missing energy field in {payload}"));
    let tval: Value =
        serde_json::from_slice(&fs::read(&timings).expect("read timings")).expect("parse timings");
    let _ = fs::remove_dir_all(&dir);
    (energy, tval)
}

#[test]
fn runtime_probe_prints_valid_json() {
    let out = Command::new(openqc_bin())
        .arg("--runtime-probe")
        .output()
        .expect("run --runtime-probe");
    assert!(
        out.status.success(),
        "runtime probe failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let v: Value = serde_json::from_slice(&out.stdout).expect("valid probe json");
    for key in [
        "cpu",
        "typical",
        "subnormal",
        "interleaved_eri_typical",
        "interleaved_eri_subnormal",
        "ao_microkernel_1m",
    ] {
        assert!(v.get(key).is_some(), "missing probe key {key}");
    }
    assert!(v["ao_microkernel_1m"]["points"].as_u64() == Some(1_000_000));
}

#[test]
fn ftz_and_rho_cutoff_preserve_b3lyp_energies_within_1e9() {
    let water = "\
%nprocshared=2
%mem=2GB
#p B3LYP/6-31G(d) SP

water

0 1
O   0.000000   0.000000   0.117297
H   0.000000   0.757200  -0.469169
H   0.000000  -0.757200  -0.469169
";
    let benzene = "\
%nprocshared=2
%mem=2GB
#p B3LYP/6-31G(d) SP

benzene

0 1
C   0.000000   1.396000   0.000000
C   1.208971   0.698000   0.000000
C   1.208971  -0.698000   0.000000
C   0.000000  -1.396000   0.000000
C  -1.208971  -0.698000   0.000000
C  -1.208971   0.698000   0.000000
H   0.000000   2.482000   0.000000
H   2.149475   1.241000   0.000000
H   2.149475  -1.241000   0.000000
H   0.000000  -2.482000   0.000000
H  -2.149475  -1.241000   0.000000
H  -2.149475   1.241000   0.000000
";
    let glycine_xyz = fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../benchmarks/molecules/glycine.xyz"
    ))
    .expect("read glycine.xyz");
    let mut glycine =
        String::from("%nprocshared=2\n%mem=2GB\n#p B3LYP/6-31G(d) SP\n\nglycine\n\n0 1\n");
    for line in glycine_xyz.lines().skip(2) {
        if !line.trim().is_empty() {
            glycine.push_str(line.trim());
            glycine.push('\n');
        }
    }

    for (label, gjf) in [
        ("water", water),
        ("benzene", benzene),
        ("glycine", &glycine),
    ] {
        let (e_ref, t_ref) = run_sp(gjf, &format!("{label}-ref"), &[("OPENQC_XC_STATS", "1")]);
        assert!(t_ref.get("xc_stats").is_some(), "{label}: missing xc_stats");
        assert!(
            t_ref["counters"]["eri_cache_ns_per_integral_per_cycle"]
                .as_f64()
                .unwrap_or(0.0)
                > 0.0,
            "{label}: expected positive eri_cache_ns_per_integral_per_cycle"
        );
        let (e_ftz, _) = run_sp(gjf, &format!("{label}-ftz"), &[("OPENQC_FTZ", "1")]);
        let (e_cut, _) = run_sp(
            gjf,
            &format!("{label}-cut"),
            &[("OPENQC_RHO_CUTOFF", "1e-14")],
        );
        assert!(
            (e_ftz - e_ref).abs() <= 1.0e-9,
            "{label} FTZ energy diff too large: ref={e_ref} ftz={e_ftz} diff={}",
            (e_ftz - e_ref).abs()
        );
        assert!(
            (e_cut - e_ref).abs() <= 1.0e-9,
            "{label} RHO_CUTOFF energy diff too large: ref={e_ref} cut={e_cut} diff={}",
            (e_cut - e_ref).abs()
        );
    }
}
