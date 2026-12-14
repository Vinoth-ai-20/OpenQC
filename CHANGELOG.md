# Changelog

## Unreleased

- **TPSS:** Set $\mu = 0.21951$ as published in Tao, Perdew, Staroverov & Scuseria (PRL 91, 146401, 2003) instead of unrounded $\beta\pi^2/3$, eliminating the `~3.8e-6 Eh` discrepancy vs LibXC (`4.05e-11 Eh` on `H2O/6-31G(d)`).
- **wB97X-D:** Fixed $c_{x,4} = 11.6386$, the small-$a$ short-range attenuation expansion, and switched correlation to Perdew & Wang (PRB 45, 13244, 1992, Table X) `PW92` parameters (`0.031091`, `0.015545`, `0.016887`), bringing `H2O/6-31G(d)` to `4.69e-13 Eh` vs LibXC and promoting `wB97X-D` out of `EXPERIMENTAL_METHODS`.

## 0.1.0 - initial public release

- Initial public pre-release of OpenQC (`openqc` CLI/RPC engine and `openqc-gui` desktop workbench).
- Pure-Rust electronic structure engine: RHF, UHF, ROHF, Kohn-Sham DFT (SVWN5, PBE, BLYP, B3LYP, B3LYP5, PBE0, TPSS, M06-2X, wB97X-D), MP2, UMP2, CCSD, CIS, TD-DFT, C-PCM / IEF-PCM / COSMO, analytical gradients, trust-radius BFGS / ML-Kriging optimization, harmonic frequencies, and optional CUDA FP64 DGEMM acceleration.
- Streaming `.log` writer, atomic `.fchk` / `.ochk` checkpoints, non-blocking JSON-RPC 2.0 daemon, OS signal cancellation, hardware execution telemetry, and experimental-method containment banners.
