# Changelog

## 0.1.1 - validation parity & safety release

> **Numerical change notice:** The TPSS and wB97X-D corrections in this release change DFT energies relative to `0.1.0` to match the published functional definitions and LibXC references.

- **TPSS:** Set $\mu = 0.21951$ as published in Tao, Perdew, Staroverov & Scuseria (PRL 91, 146401, 2003) instead of unrounded $\beta\pi^2/3$, eliminating the `~3.8e-6 Eh` discrepancy vs LibXC (`4.05e-11 Eh` on `H2O/6-31G(d)`).
- **wB97X-D:** Fixed $c_{x,4} = 11.6386$, the small-$a$ short-range attenuation expansion, and switched correlation to Perdew & Wang (PRB 45, 13244, 1992, Table X) `PW92` parameters (`0.031091`, `0.015545`, `0.016887`), bringing `H2O/6-31G(d)` to `4.69e-13 Eh` vs LibXC and promoting `wB97X-D` out of `EXPERIMENTAL_METHODS`.
- **Validation Framework:** Added the `validation/` matrix, `validation-runner` (`--slow`, `--update-readme`, `--promote --note`), `README.md` sync gates, and `bse_to_pyscf` unit tests covering 41 reference-checked rows against PySCF and Psi4.
- **Split SCF Convergence Defaults:** Energy-only single points (`RHF`, `UHF`, `ROHF`, `RKS`, `UKS`) now default to `|dE| < 1e-9 Eh` and `max|[F,D]| < 1e-5` (saving 1–2 cycles across all 7 tested molecules with energies within `1.6e-11 Eh`, Mulliken within `9.1e-7`, and dipoles within `2.4e-6 a.u.` of `SCF=VeryTight`). `Force`, `Opt`, `Freq`, `IRC`, `Scan`, `NMR`, and all post-SCF methods keep `RMS(dP) < 1e-8` and add `max|[F,D]| < 1e-6`. Active criteria and achieved values are printed in `.log` headers and summaries.
- **ECP/GenECP Finding & Safety Guard:** Confirmed OpenQC's one- and two-center ECP integrals on `I/LANL2DZ` and `HI/LANL2DZ` (`s`/`p` valence) agree with closed-form analytics (`1.6e-13 Eh`) and fixed PySCF reference generation (`1.83e-13 Eh` on `HI/LANL2DZ` RHF). Because ECP derivative terms are not wired into `gradients`, `Opt`, `Freq`, or `IRC`, those jobs now return `UnsupportedFeature` when ECPs are present; `ECP/GenECP` remains in `EXPERIMENTAL_METHODS`.

## 0.1.0 - initial public release

- Initial public pre-release of OpenQC (`openqc` CLI/RPC engine and `openqc-gui` desktop workbench).
- Pure-Rust electronic structure engine: RHF, UHF, ROHF, Kohn-Sham DFT (SVWN5, PBE, BLYP, B3LYP, B3LYP5, PBE0, TPSS, M06-2X, wB97X-D), MP2, UMP2, CCSD, CIS, TD-DFT, C-PCM / IEF-PCM / COSMO, analytical gradients, trust-radius BFGS / ML-Kriging optimization, harmonic frequencies, and optional CUDA FP64 DGEMM acceleration.
- Streaming `.log` writer, atomic `.fchk` / `.ochk` checkpoints, non-blocking JSON-RPC 2.0 daemon, OS signal cancellation, hardware execution telemetry, and experimental-method containment banners.
