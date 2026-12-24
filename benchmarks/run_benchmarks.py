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
            import ctypes

            class MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            ms = MEMORYSTATUSEX()
            ms.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms)):
                ram_mb = round(ms.ullTotalPhys / (1024.0 * 1024.0), 1)
            # Count physical processor cores via Win32 GetLogicalProcessorInformation (RelationProcessorCore = 0).
            k32 = ctypes.windll.kernel32
            buf_len = ctypes.c_ulong(0)
            k32.GetLogicalProcessorInformation(None, ctypes.byref(buf_len))
            if buf_len.value > 0:
                buf = (ctypes.c_ubyte * buf_len.value)()
                if k32.GetLogicalProcessorInformation(buf, ctypes.byref(buf_len)):
                    # SYSTEM_LOGICAL_PROCESSOR_INFORMATION: 32 bytes on 64-bit, Relationship at offset 8 (u32)
                    rec_sz = 32 if ctypes.sizeof(ctypes.c_void_p) == 8 else 24
                    rel_off = 8 if ctypes.sizeof(ctypes.c_void_p) == 8 else 4
                    cnt = 0
                    for off in range(0, buf_len.value, rec_sz):
                        rel = int.from_bytes(bytes(buf[off + rel_off : off + rel_off + 4]), "little")
                        if rel == 0:
                            cnt += 1
                    if cnt > 0:
                        phys_cores = cnt
        except Exception:
            pass
        try:
            ps_cmd = (
                "$cpu = Get-CimInstance Win32_Processor | Select-Object -First 1 Name,NumberOfCores,NumberOfLogicalProcessors; "
                "$gpu = Get-CimInstance Win32_VideoController | Select-Object -ExpandProperty Name; "
                "@{ cpu_name=$cpu.Name; phys=$cpu.NumberOfCores; logi=$cpu.NumberOfLogicalProcessors; "
                "gpus=@($gpu) } | ConvertTo-Json -Compress"
            )
            out = subprocess.check_output(
                ["powershell", "-NoProfile", "-Command", ps_cmd],
                text=True,
                stderr=subprocess.DEVNULL,
                timeout=15,
            ).strip()
            info = json.loads(out)
            if info.get("cpu_name"):
                cpu_model = str(info["cpu_name"]).strip()
            if info.get("phys"):
                phys_cores = int(info["phys"])
            if info.get("logi"):
                logical_threads = int(info["logi"])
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
                elif line.startswith("cpu cores") and phys_cores is None:
                    phys_cores = int(line.split(":", 1)[1].strip())
            for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    ram_mb = round(kb / 1024.0, 1)
                    break
        except Exception:
            pass
    elif sys_name == "Darwin":
        try:
            phys_cores = int(subprocess.check_output(["sysctl", "-n", "hw.physicalcpu"], text=True).strip())
            ram_bytes = int(subprocess.check_output(["sysctl", "-n", "hw.memsize"], text=True).strip())
            ram_mb = round(ram_bytes / (1024.0 * 1024.0), 1)
            cpu_model = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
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


def detect_power_and_throttle_state() -> dict[str, object]:
    info: dict[str, object] = {
        "ac_online": None,
        "power_plan": None,
        "cpu_cur_mhz": None,
        "cpu_max_mhz": None,
        "throttle_hint": None,
    }
    sys_name = platform.system()
    if sys_name == "Windows":
        try:
            import ctypes

            class SYSTEM_POWER_STATUS(ctypes.Structure):
                _fields_ = [
                    ("ACLineStatus", ctypes.c_ubyte),
                    ("BatteryFlag", ctypes.c_ubyte),
                    ("BatteryLifePercent", ctypes.c_ubyte),
                    ("SystemStatusFlag", ctypes.c_ubyte),
                    ("BatteryLifeTime", ctypes.c_ulong),
                    ("BatteryFullLifeTime", ctypes.c_ulong),
                ]

            sps = SYSTEM_POWER_STATUS()
            if ctypes.windll.kernel32.GetSystemPowerStatus(ctypes.byref(sps)):
                if sps.ACLineStatus == 1:
                    info["ac_online"] = True
                elif sps.ACLineStatus == 0:
                    info["ac_online"] = False
                if sps.SystemStatusFlag == 1:
                    info["throttle_hint"] = "battery_saver_active"
        except Exception:
            pass
        try:
            out = subprocess.check_output(
                ["powercfg", "/getactivescheme"],
                text=True,
                stderr=subprocess.DEVNULL,
                timeout=5,
            ).strip()
            if out:
                info["power_plan"] = out
        except Exception:
            pass
        try:
            ps_cmd = (
                "$c = Get-CimInstance Win32_Processor | Select-Object -First 1 CurrentClockSpeed,MaxClockSpeed; "
                "@{ cur=$c.CurrentClockSpeed; max=$c.MaxClockSpeed } | ConvertTo-Json -Compress"
            )
            out = subprocess.check_output(
                ["powershell", "-NoProfile", "-Command", ps_cmd],
                text=True,
                stderr=subprocess.DEVNULL,
                timeout=10,
            ).strip()
            cinfo = json.loads(out)
            if cinfo.get("cur"):
                info["cpu_cur_mhz"] = int(cinfo["cur"])
            if cinfo.get("max"):
                info["cpu_max_mhz"] = int(cinfo["max"])
        except Exception:
            pass
    elif sys_name == "Linux":
        cur_p = Path("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq")
        max_p = Path("/sys/devices/system/cpu/cpu0/cpufreq/cpuinfo_max_freq")
        if cur_p.is_file():
            try:
                info["cpu_cur_mhz"] = round(int(cur_p.read_text().strip()) / 1000.0, 1)
            except Exception:
                pass
        if max_p.is_file():
            try:
                info["cpu_max_mhz"] = round(int(max_p.read_text().strip()) / 1000.0, 1)
            except Exception:
                pass
        for ps_dir in Path("/sys/class/power_supply").glob("*"):
            online = ps_dir / "online"
            if online.is_file() and (ps_dir.name.startswith("AC") or ps_dir.name.startswith("ADP")):
                try:
                    info["ac_online"] = online.read_text().strip() == "1"
                    break
                except Exception:
                    pass
    return info


def run_cpu_calibration(openqc_bin: Path) -> dict[str, object]:
    """Fixed deterministic CPU calibration kernel (~1-2s) + timer micro-benchmark."""
    n = 48
    reps = 40
    a = [[((i * 13 + j * 7) % 101) * 0.01 for j in range(n)] for i in range(n)]
    b = [[((i * 5 + j * 11) % 97) * 0.01 for j in range(n)] for i in range(n)]
    acc = 0.0
    t0 = time.perf_counter()
    for _ in range(reps):
        for i in range(n):
            ai = a[i]
            s = 0.0
            for k in range(n):
                aik = ai[k]
                bk = b[k]
                for j in range(n):
                    s += aik * bk[j]
            acc += s
    kernel_secs = time.perf_counter() - t0
    timer_ns = None
    try:
        bench_out = json.loads(
            subprocess.check_output([str(openqc_bin), "--bench-timers"], text=True).strip()
        )
        timer_ns = float(bench_out["ns_per_call"])
    except Exception:
        pass
    power = detect_power_and_throttle_state()
    print(
        f"[calibration] matmul_kernel={kernel_secs:.4f}s | timer={timer_ns} ns/call | "
        f"AC={power['ac_online']} | CPU={power['cpu_cur_mhz']}/{power['cpu_max_mhz']} MHz | "
        f"plan={power['power_plan']}"
    )
    return {
        "kernel": f"python_matmul_{n}x{n}x{reps}",
        "kernel_secs": kernel_secs,
        "checksum": round(acc, 6),
        "timer_ns_per_call": timer_ns,
        "power_state": power,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Run OpenQC benchmark matrix")
    parser.add_argument("--bin", help="Path to release openqc binary")
    parser.add_argument("--machine-id", help="Override machine identifier for result filename")
    parser.add_argument("--repeats", type=int, help="Override repeat count (default from bench.toml)")
    parser.add_argument("--cases", help="Comma-separated list of case IDs to run (default: all)")
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run quick pre-commit benchmark set (water_b3lyp_optfreq, benzene_rhf_sp, benzene_b3lyp_sp, glycine_b3lyp_force) and compare against last valid result",
    )
    parser.add_argument("--no-overhead", action="store_true", help="Skip the timer overhead micro-benchmark")
    parser.add_argument("--allow-dirty", action="store_true", help="Allow running on a dirty git working tree (labels output as -dirty)")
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
    porcelain = subprocess.check_output(
        ["git", "status", "--porcelain"], cwd=REPO_ROOT, text=True
    ).splitlines()
    dirty_entries = []
    for line in porcelain:
        if not line.strip():
            continue
        p = line[3:].strip().strip('"').replace("\\", "/")
        if p.startswith("benchmarks/results/") or p == "benchmarks/REPORT.md":
            continue
        dirty_entries.append(line)
    git_dirty = bool(dirty_entries)
    if git_dirty and not args.allow_dirty:
        print("ERROR: git working tree has uncommitted changes outside benchmarks/results/ and benchmarks/REPORT.md:")
        for e in dirty_entries:
            print(f"  {e}")
        print("Commit or stash changes, or pass --allow-dirty to label the results file as dirty.")
        return 1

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

    if args.quick:
        quick_ids = {
            "water_b3lyp_optfreq",
            "benzene_rhf_sp",
            "benzene_b3lyp_sp",
            "glycine_b3lyp_force",
        }
        cases_to_run = [c for c in cases_to_run if c["id"] in quick_ids]
        if args.repeats is None:
            repeats = 1
    if args.cases:
        wanted = {x.strip() for x in args.cases.split(",") if x.strip()}
        cases_to_run = [c for c in cases_to_run if c["id"] in wanted]

    results = []
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        for case in cases_to_run:
            gjf = build_gjf(case, molecules, case.get("nproc"))
            warm = run_once(openqc_bin, gjf, case["backend"], True, tmp_dir)
            print(f"[{case['id']}] warmup: wall={warm['total_wall_secs']:.4f}s cli={warm['cli_wall_secs']:.4f}s")
            runs = []
            for r_idx in range(repeats):
                run_res = run_once(openqc_bin, gjf, case["backend"], True, tmp_dir)
                runs.append(run_res)
                print(
                    f"[{case['id']}] run {r_idx + 1}/{repeats}: wall={run_res['total_wall_secs']:.4f}s cli={run_res['cli_wall_secs']:.4f}s"
                )
            runs_sorted = sorted(runs, key=lambda x: x["total_wall_secs"])
            median_run = runs_sorted[len(runs_sorted) // 2]
            wall_vals = [r["total_wall_secs"] for r in runs]
            min_wall = min(wall_vals)
            max_wall = max(wall_vals)
            spread_wall = max_wall - min_wall
            req_threads = int(case.get("nproc", max_threads))
            phys_c = host.get("physical_cores")
            distinct_phys = min(req_threads, int(phys_c)) if phys_c else None
            results.append(
                {
                    "id": case["id"],
                    "method": case["method"],
                    "basis": case["basis"],
                    "job": case["job"],
                    "backend": case["backend"],
                    "nproc": req_threads,
                    "requested_threads": req_threads,
                    "distinct_physical_cores_in_use": distinct_phys,
                    "wall_secs_all": wall_vals,
                    "cli_wall_secs_all": [r["cli_wall_secs"] for r in runs],
                    "min_wall_secs": min_wall,
                    "median_wall_secs": median_run["total_wall_secs"],
                    "max_wall_secs": max_wall,
                    "spread_wall_secs": spread_wall,
                    "median_cli_wall_secs": median_run["cli_wall_secs"],
                    "total_energy_ha": median_run["total_energy_ha"],
                    "timings": median_run["timings"],
                }
            )

        if args.no_overhead:
            overhead_payload = {"skipped": True}
            calibration_payload = run_cpu_calibration(openqc_bin)
        else:
            calibration_payload = run_cpu_calibration(openqc_bin)
            bench_out = json.loads(
                subprocess.check_output([str(openqc_bin), "--bench-timers"], text=True).strip()
            )
            ns_per_call = float(bench_out["ns_per_call"])
            ref_case = next(
                (r for r in results if r["id"] == "benzene_b3lyp_sp"),
                results[0],
            )
            total_calls = sum(int(s["calls"]) for s in ref_case["timings"]["stages"])
            est_secs = (total_calls * ns_per_call) / 1.0e9
            wall_s = float(ref_case["median_wall_secs"])
            overhead_pct = 100.0 * est_secs / wall_s if wall_s > 0 else 0.0
            print(
                f"[overhead micro-bench] {ns_per_call:.2f} ns/call x {total_calls} calls "
                f"= {est_secs:.6f}s on {ref_case['id']} ({wall_s:.4f}s) -> {overhead_pct:.4f}%"
            )
            overhead_payload = {
                "method": "micro_benchmark",
                "case_id": ref_case["id"],
                "iterations": int(bench_out["iterations"]),
                "ns_per_call": ns_per_call,
                "job_timer_calls": total_calls,
                "estimated_overhead_secs": est_secs,
                "job_median_wall_secs": wall_s,
                "overhead_percent": overhead_pct,
            }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    dirty_suffix = "-dirty" if git_dirty else ""
    out_path = RESULTS_DIR / f"{machine_id}-{today}-{git_commit}{dirty_suffix}.json"
    out_payload = {
        "machine_id": machine_id,
        "date": today,
        "openqc_version": openqc_ver,
        "git_commit": git_commit,
        "git_dirty": git_dirty,
        "host": host,
        "warmup_runs": 1,
        "repeats": repeats,
        "calibration": calibration_payload,
        "timer_overhead_check": overhead_payload,
        "cases": results,
    }
    out_path.write_text(json.dumps(out_payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote benchmark results to {out_path}")
    if args.quick:
        cands = sorted(
            (p for p in RESULTS_DIR.glob(f"{machine_id}-*.json") if p != out_path and "dirty" not in p.name),
            reverse=True,
        )
        if cands:
            prev = json.loads(cands[0].read_text(encoding="utf-8"))
            prev_by_id = {c["id"]: c for c in prev.get("cases", [])}
            print(f"\nQuick comparison vs {cands[0].name} (spread-aware):")
            for c in results:
                p = prev_by_id.get(c["id"])
                if not p:
                    print(f"  {c['id']:<24} {c['median_wall_secs']:.3f}s (new)")
                    continue
                cur_s = float(c["median_wall_secs"])
                old_s = float(p["median_wall_secs"])
                spread = max(float(p.get("spread_wall_secs", 0.0)), old_s * 0.03)
                diff = cur_s - old_s
                label = "no change" if abs(diff) <= spread else ("faster" if diff < 0 else "slower")
                print(f"  {c['id']:<24} {old_s:.3f}s -> {cur_s:.3f}s (diff={diff:+.3f}s, tol={spread:.3f}s) [{label}]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
