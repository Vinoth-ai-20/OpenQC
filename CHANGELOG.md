# Changelog

## 0.1.0 - initial public release

- Initial public pre-release of OpenQC (`openqc` CLI/RPC engine and `openqc-gui` desktop workbench).
- Pure-Rust electronic structure engine: RHF, UHF, ROHF, Kohn-Sham DFT (SVWN5, PBE, BLYP, B3LYP, B3LYP5, PBE0, TPSS, M06-2X, wB97X-D), MP2, UMP2, CCSD, CIS, TD-DFT, C-PCM / IEF-PCM / COSMO, analytical gradients, trust-radius BFGS / ML-Kriging optimization, harmonic frequencies, and optional CUDA FP64 DGEMM acceleration.
- Streaming `.log` writer, atomic `.fchk` / `.ochk` checkpoints, non-blocking JSON-RPC 2.0 daemon, OS signal cancellation, hardware execution telemetry, and experimental-method containment banners.
