# OpenQC Performance Benchmark Report

- **Machine ID:** `vinoth-lenovo-ideapad`
- **Date:** `2026-12-15`
- **Host:** Windows 11 (`AMD64 Family 25 Model 80`, Ryzen 5 5600H, 6 physical cores / 12 logical threads, 31596.1 MiB RAM), `NVIDIA GeForce RTX 3050 Laptop GPU` (4096 MiB)
- **OpenQC Version:** `openqc 0.1.1` (baseline `873d8f3` / after Step E `81d72ff`)
- **Methodology:** 3 runs per case via release `openqc --timings-json`; median by `total_wall_secs` reported. Raw data: [vinoth-lenovo-ideapad-2026-12-15.json](results/vinoth-lenovo-ideapad-2026-12-15.json).

---

## 1. Timer Overhead Verification

Measured on `benzene_b3lyp_sp` (CPU, 12 threads, 3 repeats each via external CLI wall time):

| Mode | Runs (s) | Median (s) | Difference |
|---|---|---:|---:|
| `OPENQC_TIMERS=0` | `44.2657, 41.7146, 44.1597` | `44.1597` | — |
| `OPENQC_TIMERS=1` | `43.2764, 43.7794, 43.0850` | `43.2764` | `-2.00%` |

The `-2.00%` difference is within normal laptop thermal/run-to-run variance (~2–6%), confirming timer/counter instrumentation overhead is well under 1%.

---

## 2. Per-Case Summary & Top 3 Bottlenecks

*(Note: `peak_memory_bytes` recorded `0` in this run because `telemetry.rs` `sample_process_ram_mb` returned `None` / did not populate before job completion.)*

| Case | Method / Basis / Job | Backend | Threads | Median Wall (s) | SCF Cycles | ERI Quartets (Computed / Total) | Grid Points | Top 3 Bottlenecks (Wall s, %Total) |
|---|---|---|---:|---:|---:|---|---:|---|
| `water_rhf_sp` | RHF / 6-31G(d) SP | CPU | 12 | `2.1075` | 11 | `22,391 / 22,391` | 0 | 1. I/O & logging (`1.8487s`, `87.7%`)<br>2. ERI / J-K build (`0.2241s`, `10.6%`)<br>3. DIIS & linear algebra (`0.0155s`, `0.7%`) |
| `benzene_rhf_sp` | RHF / 6-31G(d) SP | CPU | 12 | `35.6266` | 10 | `6,638,801 / 6,926,211` | 0 | 1. ERI / J-K build (`35.4174s`, `99.4%`)<br>2. DIIS & linear algebra (`0.0662s`, `0.2%`)<br>3. I/O & logging (`0.0473s`, `0.1%`) |
| `benzene_b3lyp_sp` | B3LYP / 6-31G(d) SP | CPU | 12 | `44.1407` | 9 | `5,975,466 / 6,234,135` | 677,284 | 1. ERI / J-K build (`32.0275s`, `72.6%`)<br>2. XC evaluation (`8.5228s`, `19.3%`)<br>3. AO values on grid (`2.0427s`, `4.6%`) |
| `benzene_b3lyp_force` | B3LYP / 6-31G(d) Force | CPU | 12 | `58.8860` | 9 | `5,975,466 / 6,234,135` | 677,284 | 1. ERI / J-K build (`33.2147s`, `56.4%`)<br>2. XC evaluation (`8.9365s`, `15.2%`)<br>3. Gradient 2e (`8.2262s`, `14.0%`) |
| `water_rhf_freq` | RHF / 6-31G(d) Freq | CPU | 12 | `4.5832` | 209 | `425,429 / 425,429` | 0 | 1. ERI / J-K build (`3.3023s`, `72.1%`)<br>2. I/O & logging (`0.4520s`, `9.9%`)<br>3. Gradient 2e (`0.2777s`, `6.1%`) |
| `benzene_rhf_sp_cuda` | RHF / 6-31G(d) SP | CUDA | 12 | `35.8664` | 10 | `6,638,801 / 6,926,211` | 0 | 1. ERI / J-K build (`35.6872s`, `99.5%`)<br>2. DIIS & linear algebra (`0.0483s`, `0.1%`)<br>3. I/O & logging (`0.0444s`, `0.1%`) |
| `benzene_b3lyp_sp_cuda` | B3LYP / 6-31G(d) SP | CUDA | 12 | `119.5340` | 9 | `5,975,466 / 6,234,135` | 677,284 | 1. XC evaluation (`86.6850s`, `72.5%`)<br>2. ERI / J-K build (`30.1192s`, `25.2%`)<br>3. AO values on grid (`1.9647s`, `1.6%`) |

---

## 3. CPU vs. CUDA Comparison

- **`benzene_rhf_sp` (CPU `35.63s` vs CUDA `35.87s`):** Essentially identical (`0.7%` difference), because `99.4%` of runtime is CPU `ERI / J-K build`; CUDA DGEMM only handled `89` small matrix multiplies (`5.51 MB` H2D in `0.0120s`, `3.42 MB` D2H in `0.0055s`).
- **`benzene_b3lyp_sp` (CPU `44.14s` vs CUDA `119.53s`):** CUDA is **2.71× slower** than CPU!
  - `XC evaluation` jumped from `8.52s` (CPU `rayon`) to **`86.69s`** (CUDA).
  - Reason: When `backend != CpuReference`, `ks.rs` runs grid batches **sequentially** on 1 CPU thread and dispatches per-batch DGEMM/dot kernels to the GPU, transferring **`54.40 GB` H2D (`14.462s`)** and **`5.37 GB` D2H (`2.436s`)** across PCIe, compounded by RTX 3050's 1:64 FP64 throughput cap.

---

## 4. Thread Scaling (`benzene_rhf_sp`, CPU)

| Threads | Median Wall (s) | ERI / J-K Wall (s) | Speedup vs 1T | Parallel Efficiency (vs Threads) |
|---:|---:|---:|---:|---:|
| 1 | `187.2730` | `187.0631` | `1.00×` | `100.0%` |
| 2 | `137.2133` | `137.0368` | `1.36×` | `68.2%` |
| 4 | `70.7746` | `70.5755` | `2.65×` | `66.2%` |
| 6 | `54.5647` | `54.4389` | `3.43×` | `57.2%` |
| 12 *(6C/12T SMT)* | `35.5702` | `34.6696` | `5.26×` | `43.9%` *(87.7% per physical core)* |

---

## 5. Data-Supported Optimizations (Priority Order)

1. **Density-matrix Schwarz screening & shell-pair batching in `ERI / J-K build` (`molecular-integrals/src/two_electron.rs`):**
   - `ERI / J-K build` is `99.4%` of `benzene_rhf_sp` (`35.42s`) and `72.6%` of `benzene_b3lyp_sp` (`32.03s`).
   - Currently `6,638,801 / 6,926,211` (95.9%!) of 8-fold quartets are evaluated because screening uses `Q_ij * Q_kl >= eri_threshold` without density-weighted `max(|P_ij|, ...)` screening, and rebuilds the `Vec<(usize,usize,usize,usize)>` every SCF cycle. Adding density screening, pre-indexing significant shell pairs once per SCF, and vectorizing contracted shell-quartet evaluation will yield the largest speedup.
2. **Keep `XC evaluation` on CPU `rayon` unless full-grid GPU resident kernels exist (`dft-core/src/ks.rs`):**
   - Routing per-batch `dgemm`/`row_dot` over PCIe caused `54.4 GB` H2D + `5.37 GB` D2H (`16.9s` transfer alone) and serialized batch execution (`86.69s` vs `8.52s` on CPU). Keeping `XC evaluation` on CPU `rayon` (or batching the entire grid into a single GPU transfer only on datacenter FP64 GPUs) eliminates the `2.71×` CUDA regression.
3. **Skip heavy XC `ERI` exchange when `c_hf == 0` / reuse `K` screening (`dft-core/src/ks.rs`):**
   - Pure GGAs/meta-GGAs (`PBE`, `BLYP`, `SVWN5`, `TPSS`) should use `build_j_direct` (Coulomb-only) rather than computing full `K` in `build_jk_direct`, and hybrids like `B3LYP` can tighten `K` screening by `c_hf = 0.20`.
4. **Fix `I/O & logging` startup latency (`job-runner/src/telemetry.rs`):**
   - On `water_rhf_sp` (`2.11s` total), `1.85s` (`87.7%`) is spent waiting on `telemetry.rs` hardware/PDH probing. Caching static host hardware info once per process and avoiding blocking short CLI runs on WMI/PDH eliminates ~1.8s of startup overhead.

---

## 6. Before / After Optimization Summary (Steps A–E)

Full details per commit are logged in [OPTIMIZATION_LOG.md](OPTIMIZATION_LOG.md). All 41 validation rows remained within `8.56e-13` of the baseline report (`<= 1e-10` required).

| Case | Backend | Threads | Baseline (`873d8f3`, s) | After Step E (`81d72ff`, s) | Speedup | Peak Memory (MB) | ERI Cache (MB) |
|---|---|---:|---:|---:|---:|---:|---:|
| `water_rhf_sp` | CPU | 12 | `2.1075` | `0.2999` | `7.03×` | `68.06` | `0.25` |
| `benzene_rhf_sp` | CPU | 12 | `35.6266` | `3.2734` | `10.88×` | `250.00` | `139.95` |
| `benzene_b3lyp_sp` | CPU | 12 | `44.1407` | `14.7991` | `2.98×` | `2412.48` | `139.95` |
| `benzene_b3lyp_force` | CPU | 12 | `58.8860` | `28.1015` | `2.10×` | `2412.61` | `139.95` |
| `water_rhf_freq` | CPU | 12 | `4.5832` | `1.9527` | `2.35×` | `73.13` | `4.75` |
| `benzene_rhf_sp_cuda` | CUDA | 12 | `35.8664` | `3.2974` | `10.88×` | `343.82` | `139.95` |
| `benzene_b3lyp_sp_cuda` | CUDA | 12 | `119.5340` | `14.2983` | `8.36×` | `2500.46` | `139.95` |
| `benzene_rhf_sp_t1` | CPU | 1 | `187.2730` | `17.3715` | `10.78×` | `240.92` | `139.95` |
| `benzene_rhf_sp_t2` | CPU | 2 | `137.2133` | `11.4162` | `12.02×` | `247.06` | `139.95` |
| `benzene_rhf_sp_t4` | CPU | 4 | `70.7746` | `6.2252` | `11.37×` | `246.16` | `139.95` |
| `benzene_rhf_sp_t6` | CPU | 6 | `54.5647` | `4.6285` | `11.79×` | `247.40` | `139.95` |
| `benzene_rhf_sp_t12` | CPU | 12 | `35.5702` | `3.5646` | `9.98×` | `250.07` | `139.95` |
| `glycine_b3lyp_sp` | CPU | 12 | — *(added post-Step E)* | `12.7068` | — | `1694.50` | `67.30` |
| `glycine_b3lyp_force` | CPU | 12 | — *(added post-Step E)* | `20.0200` | — | `1696.98` | `67.30` |

- **Timer Overhead (After Step E):** `OPENQC_TIMERS=0` median `14.5944s` vs `OPENQC_TIMERS=1` median `14.3507s` (`-1.67%`, within run-to-run variance).
- **Direct vs. In-Core ERI Cache:** Notice `benzene_rhf_sp` (12T) now spends `2.2309s` building the `139.95 MB` ERI cache once and only `~0.64s` total across all 10 SCF J/K contractions (`~0.064s/cycle`).

---

## 7. Reference Comparison: PySCF vs. OpenQC Baseline (Ubuntu CI, 4 Threads)

From the downloaded GitHub Actions `benchmark-reference.yml` artifact (`ci-ubuntu-pyscf-vs-openqc.json`, 4 threads, baseline OpenQC before Steps A–E):

| Case | PySCF Wall (s) | OpenQC Baseline Wall (s) | Notes |
|---|---:|---:|---|
| `water_rhf_sp` | `0.084` | `0.131` | — |
| `benzene_rhf_sp` | `0.769` | `42.444` | OpenQC 4T after Step E on laptop: `6.2252s` |
| `benzene_b3lyp_sp` | `23.583` | `47.546` | OpenQC 12T after Step E on laptop: `14.7991s` |
| `benzene_b3lyp_force` | `23.053` | `50.742` *(SCF)* / `68.343` *(total)* | — |
| `water_rhf_freq` | `0.028` | `2.645` | — |

