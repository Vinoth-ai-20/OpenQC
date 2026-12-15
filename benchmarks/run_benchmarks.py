#!/usr/bin/env python3
"""Machine-agnostic OpenQC benchmark harness.

Reads `benchmarks/bench.toml`, runs each case 3 times via the release `openqc` CLI
with `--timings-json`, takes the median by total wall time, measures timer overhead
(`OPENQC_TIMERS=0` vs `1`), and writes `benchmarks/results/<machine>-<date>.json`.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import platform
import re
import shutil
import socket
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

try:
    import tomllib
except ImportError:  # pragma: no cover
    import tomli as tomllib  # type: ignore

REPO_ROOT = Path(__file__).resolve().parent.parent
BENCH_DIR = REPO_ROOT / "benchmarks"
RESULTS_DIR = BENCH_DIR / "results"


def resolve_openqc_bin(explicit: str | None) -> Path:
    if explicit:
        return Path(explicit)
    exe = "openqc.exe" if os.name == "nt" else "openqc"
    cand = REPO_ROOT / "target" / "release" / exe
    if cand.is_file():
        return cand
    raise FileNotFoundError(
        f"Release binary not found at {cand}. Build with: cargo build --release --locked --bin openqc"
    )


def detect_host_info() -> dict[str, object]:
    sys_name = platform.system()
    cpu_model = platform.processor() or platform.machine()
    phys_cores = None
    logical_threads = os.cpu_count() or 1
    ram_mb = None
    gpu_name = None

    if sys_name == "Windows":
        try:
            ps_cmd = (
                "$cpu = Get-CimInstance Win32_Processor | Select-Object -First 1 Name,NumberOfCores,NumberOfLogicalProcessors; "
                "$cs = Get-CimInstance Win32_ComputerSystem | Select-Object -First 1 TotalPhysicalMemory; "
                "$gpu = Get-CimInstance Win32_VideoController | Select-Object -ExpandProperty Name; "
                "@{ cpu_name=$cpu.Name; phys=$cpu.NumberOfCores; logi=$cpu.NumberOfLogicalProcessors; "
                "ram_mb=[math]::Round($cs.TotalPhysicalMemory/1MB,1); gpus=@($gpu) } | ConvertTo-Json -Compress"
            )
            out = subprocess.check_output(
                ["powershell", "-NoProfile", "-Command", ps_cmd],
                text=True,
                stderr=subprocess.DEVNULL,
                timeout=10,
            ).strip()
            info = json.loads(out)
            if info.get("cpu_name"):
                cpu_model = str(info["cpu_name"]).strip()
            if info.get("phys"):
                phys_cores = int(info["phys"])
            if info.get("logi"):
                logical_threads = int(info["logi"])
            if info.get("ram_mb"):
                ram_mb = float(info["ram_mb"])
            gpus = [str(g).strip() for g in info.get("gpus", []) if g]
            nvidia = [g for g in gpus if "nvidia" in g.lower()]
            gpu_name = ", ".join(nvidia) if nvidia else (", ".join(gpus) if gpus else None)
        except Exception:
            pass
    elif sys_name == "Linux":
        try:
            for line in Path("/proc/cpuinfo").read_text(encoding="utf-8").splitlines():
                if line.startswith("model name"):
                    cpu_model = line.split(":", 1)[1].strip()
                    break
            for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    ram_mb = round(kb / 1024.0, 1)
                    break
        except Exception:
            pass

    if shutil.which("nvidia-smi"):
        try:
            nv = subprocess.check_output(
                ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"],
                text=True,
                stderr=subprocess.DEVNULL,
                timeout=5,
            ).strip()
            if nv:
                gpu_name = nv.splitlines()[0].strip()
        except Exception:
            pass

    return {
        "os": platform.platform(),
        "cpu_model": cpu_model,
        "physical_cores": phys_cores,
        "logical_threads": logical_threads,
        "ram_mb": ram_mb,
        "gpu": gpu_name,
        "has_nvidia_gpu": bool(gpu_name and ("nvidia" in gpu_name.lower() or "rtx" in gpu_name.lower() or "gtx" in gpu_name.lower() or "tesla" in gpu_name.lower() or "a100" in gpu_name.lower() or "h100" in gpu_name.lower())),
    }


def sanitize_id(s: str) -> str:
    return re.sub(r"[^a-zA-Z0-9_-]+", "-", s).strip("-").lower() or "machine"


def load_xyz_atoms(path: Path) -> list[list[object]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    n = int(lines[0].strip())
    atoms = []
    for line in lines[2 : 2 + n]:
        parts = line.split()
        atoms.append([parts[0], float(parts[1]), float(parts[2]), float(parts[3])])
    return atoms


def build_gjf(case: dict, molecules: dict, nproc: int | None) -> str:
    if "xyz_file" in case:
        atoms = load_xyz_atoms(REPO_ROOT / case["xyz_file"])
        charge = int(case.get("charge", 0))
        mult = int(case.get("multiplicity", 1))
    else:
        mol = molecules[case["molecule"]]
        atoms = mol["atoms"]
        charge = int(mol["charge"])
        mult = int(mol["multiplicity"])

    job_kw = "" if case["job"] == "SP" else f" {case['job']}"
    lines = []
    if nproc is not None:
        lines.append(f"%nprocshared={nproc}")
    lines.append(f"#P {case['method']}/{case['basis']}{job_kw}")
    lines.append("")
    lines.append(f"OpenQC benchmark {case['id']}")
    lines.append("")
    lines.append(f"{charge} {mult}")
    for sym, x, y, z in atoms:
        lines.append(f"{sym} {float(x):.12f} {float(y):.12f} {float(z):.12f}")
    lines.append("")
    return "\n".join(lines)


def run_once(
    openqc_bin: Path,
    gjf_text: str,
    backend: str,
    timers_enabled: bool,
    tmp_dir: Path,
) -> dict:
    gjf_path = tmp_dir / "job.gjf"
    log_path = tmp_dir / "job.log"
    timings_path = tmp_dir / "timings.json"
    gjf_path.write_text(gjf_text, encoding="utf-8")

    env = os.environ.copy()
    env["OPENQC_TIMERS"] = "1" if timers_enabled else "0"

    t0 = time.perf_counter()
    proc = subprocess.run(
        [
            str(openqc_bin),
            "run",
            str(gjf_path),
            "--backend",
            backend,
            "--log",
            str(log_path),
            "--timings-json",
            str(timings_path),
            "--json",
        ],
        capture_output=True,
        text=True,
        env=env,
        check=True,
    )
    cli_wall_secs = time.perf_counter() - t0
    timings = json.loads(timings_path.read_text(encoding="utf-8"))
    payload = json.loads(proc.stdout)
    return {
        "cli_wall_secs": cli_wall_secs,
        "total_wall_secs": float(timings["total_wall_secs"]),
        "timings": timings,
        "total_energy_ha": payload.get("total_energy_ha"),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run OpenQC benchmark matrix")
    parser.add_argument("--bin", help="Path to release openqc binary")
    parser.add_argument("--machine-id", help="Override machine identifier for result filename")
    parser.add_argument("--repeats", type=int, help="Override repeat count (default from bench.toml)")
    args = parser.parse_args()

    openqc_bin = resolve_openqc_bin(args.bin)
    cfg = tomllib.loads((BENCH_DIR / "bench.toml").read_text(encoding="utf-8"))
    repeats = args.repeats or int(cfg["settings"]["repeats"])
    molecules = cfg["molecules"]
    host = detect_host_info()
    machine_id = sanitize_id(args.machine_id or socket.gethostname())
    today = dt.date.today().isoformat()

    openqc_ver = subprocess.check_output([str(openqc_bin), "--version"], text=True).strip()
    git_commit = subprocess.check_output(
        ["git", "rev-parse", "--short", "HEAD"], cwd=REPO_ROOT, text=True
    ).strip()

    cases_to_run: list[dict] = []
    for c in cfg["cases"]:
        if "xyz_file" in c and not (REPO_ROOT / c["xyz_file"]).is_file():
            print(f"Skipping {c['id']}: {c['xyz_file']} not found")
            continue
        if c.get("requires_gpu") and not host["has_nvidia_gpu"]:
            print(f"Skipping {c['id']}: no NVIDIA GPU detected")
            continue
        cases_to_run.append(dict(c))

    max_threads = int(host["logical_threads"])
    for nt in cfg["settings"]["thread_scaling"]:
        nt_i = int(nt)
        if nt_i <= max_threads:
            cases_to_run.append(
                {
                    "id": f"benzene_rhf_sp_t{nt_i}",
                    "molecule": "benzene",
                    "method": "RHF",
                    "basis": "6-31G(d)",
                    "job": "SP",
                    "backend": "cpu",
                    "nproc": nt_i,
                }
            )

    results = []
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        for case in cases_to_run:
            gjf = build_gjf(case, molecules, case.get("nproc"))
            runs = []
            for r_idx in range(repeats):
                run_res = run_once(openqc_bin, gjf, case["backend"], True, tmp_dir)
                runs.append(run_res)
                print(
                    f"[{case['id']}] run {r_idx + 1}/{repeats}: wall={run_res['total_wall_secs']:.4f}s cli={run_res['cli_wall_secs']:.4f}s"
                )
            runs_sorted = sorted(runs, key=lambda x: x["total_wall_secs"])
            median_run = runs_sorted[len(runs_sorted) // 2]
            results.append(
                {
                    "id": case["id"],
                    "method": case["method"],
                    "basis": case["basis"],
                    "job": case["job"],
                    "backend": case["backend"],
                    "nproc": case.get("nproc", max_threads),
                    "wall_secs_all": [r["total_wall_secs"] for r in runs],
                    "cli_wall_secs_all": [r["cli_wall_secs"] for r in runs],
                    "median_wall_secs": median_run["total_wall_secs"],
                    "median_cli_wall_secs": median_run["cli_wall_secs"],
                    "total_energy_ha": median_run["total_energy_ha"],
                    "timings": median_run["timings"],
                }
            )

        # Measure timer overhead on benzene_b3lyp_sp (OPENQC_TIMERS=0 vs 1)
        ov_case = next(c for c in cfg["cases"] if c["id"] == "benzene_b3lyp_sp")
        ov_gjf = build_gjf(ov_case, molecules, None)
        t_off = [run_once(openqc_bin, ov_gjf, "cpu", False, tmp_dir)["cli_wall_secs"] for _ in range(repeats)]
        t_on = [run_once(openqc_bin, ov_gjf, "cpu", True, tmp_dir)["cli_wall_secs"] for _ in range(repeats)]
        med_off = statistics.median(t_off)
        med_on = statistics.median(t_on)
        overhead_pct = 100.0 * (med_on - med_off) / med_off if med_off > 0 else 0.0
        print(
            f"[overhead benzene_b3lyp_sp] OPENQC_TIMERS=0 median={med_off:.4f}s, "
            f"OPENQC_TIMERS=1 median={med_on:.4f}s, diff={overhead_pct:+.2f}%"
        )

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / f"{machine_id}-{today}.json"
    out_payload = {
        "machine_id": machine_id,
        "date": today,
        "openqc_version": openqc_ver,
        "git_commit": git_commit,
        "host": host,
        "repeats": repeats,
        "timer_overhead_check": {
            "case_id": "benzene_b3lyp_sp",
            "timers_off_cli_secs": t_off,
            "timers_on_cli_secs": t_on,
            "median_off_secs": med_off,
            "median_on_secs": med_on,
            "overhead_percent": overhead_pct,
        },
        "cases": results,
    }
    out_path.write_text(json.dumps(out_payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote benchmark results to {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
