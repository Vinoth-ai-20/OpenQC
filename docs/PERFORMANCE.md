# OpenQC Performance

## CI Comparison vs PySCF (Commit `33010f6`, 4 Threads)

Matched settings: conventional (non-density-fitted) integrals, unpruned `(99, 590)` Becke-Treutler-Lebedev grids, `4` threads, `%mem=8GB`, matched SCF convergence tolerances, 3 interleaved repeats (median reported).

| Case | OpenQC / PySCF Ratio (`Xeon 6975P-C` / `EPYC 7763`) | Notes |
|---|---|---|
| `B3LYP` SP | `0.16` to `0.24` | OpenQC is `4.2×` to `6.2×` faster than PySCF |
| `B3LYP` Force | `0.29` to `0.59` | OpenQC is `1.7×` to `3.4×` faster than PySCF; Step AC optimizes Gradient XC |
| `benzene` `RHF` SP | `1.29` to `1.86` | Conventional integrals |
| `water` `RHF` Freq | `1.58` to `1.75` | Finite-difference Hessian |

## Methodology & Calibration Guard

- Every local benchmark run (`benchmarks/run_benchmarks.py`) records a deterministic CPU calibration kernel (`python_matmul_48x48x40`), the `openqc --bench-timers` micro-benchmark, power state, and CPU MHz.
- `benchmarks/generate_report.py` flags any run deviating more than `15%` from the machine's best calibration and suppresses `faster` / `slower` / `no change` comparisons.
- See [benchmarks/REPORT.md](../benchmarks/REPORT.md) and [benchmarks/OPTIMIZATION_LOG.md](../benchmarks/OPTIMIZATION_LOG.md) for the full optimization history and stage breakdowns.

## Memory Trade-off

- When `InCoreEriCache` or `PrecomputedGridAo` exceeds the runtime memory budget, OpenQC falls back to direct J/K and per-batch AO recomputation (`~2.2–3.3×` wall-time slowdown on 2-monomer glycine clusters, matching energies to `≤ 3.1e-12 Eh`).
- Always inspect `ao_cache_used` and `eri_cache_used` in `--timings-json`.
