# Runtime Diagnostics Notes

## Why `OPENQC_FTZ` and `OPENQC_RHO_CUTOFF` stay default off

Six GitHub Actions `runtime-diagnostics.yml` runs across four CPU families
(`Intel Xeon 6975P-C`, `Intel Xeon 8573C`, `AMD EPYC 7763`, and `AMD EPYC 9V74`,
4 threads) showed:

- **`OPENQC_FTZ=1`:** No measurable speedup on any runner. Real XC evaluations
  produce zero subnormal intermediates.
- **`OPENQC_RHO_CUTOFF=1e-14`:** No measurable speedup on any runner.
- **`OPENQC_NO_AVX2=1`:** Disabling AVX2+FMA dispatch slowed down every runner,
  confirming the dispatch helps on both Intel and AMD.
- **`libm` micro-benchmarks:** Comparable across all four CPU families.

## Root Cause of the Earlier Xeon vs EPYC Gap

1. **Disabled AO-on-grid cache in `benchmark-reference.yml`:** The workflow
   omitted `%mem`, causing `RuntimeResourceBudget` to default to 50% of host
   RAM and `ao_cache_budget_bytes = effective_ram_bytes / 4` (1/8 of host RAM).
   When the unpruned `(99, 590)` AO cache exceeded that budget, OpenQC fell back
   to recomputing AO values on every SCF cycle (`XC evaluation` jumped from
   `~3.2 s` to `~37.6 s`).
2. **Unoptimized AO evaluation kernel:** `eval_shell_and_grad` recomputed
   `cartesian_normalization`, `cartesian_tuples`, and `powi` per primitive per
   grid point. Step Y replaced this with precomputed shell data and direct
   `s`/`p`/`d` fast paths shared by both the cached precompute and recompute
   paths, plus explicit `ao_cache_used` / `eri_cache_used` logging and JSON
   fields.
