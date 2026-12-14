# OpenQC Validation Matrix

This directory holds the reference-generation script (`generate_references.py`), pure-Python BSE-to-PySCF converter (`bse_to_pyscf.py`), unit tests (`test_bse_to_pyscf.py`), molecular definitions (`molecules.toml`), matrix specification (`matrix.toml`), generated reference JSONs (`reference/*.json`), and the latest validation report (`report.md`).

## Reference-Input Verification Policy

Every external-program reference-side input transformation (such as converting Basis Set Exchange JSON basis sets or ECPs into PySCF's internal representation) must be checked by a dedicated parameter-table row (e.g., `ecp_params_*`) and unit-tested independently of the reference solver. On `I/LANL2DZ`, an initial `336.6 Eh` eigenvalue mismatch between OpenQC and PySCF was traced not to OpenQC's ECP integrals—which matched an independent closed-form analytic calculation to `1.6e-13 Eh`—but to `load_bse_for_pyscf` indexing ECP terms by `r_exponent` instead of `r_exponent + 2` and truncating at `range(max_r + 1)`. That bug silently dropped the `r^-2` and `r^-1` terms (reducing 5 terms per channel to 3), which was immediately caught by `ecp_params_i_lanl2dz` (`OpenQC 5 vs ref 3`).
