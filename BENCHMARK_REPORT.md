# OpenQC-RS Reproducible Benchmark & Hardware Report

**Date:** 2026-11-30  
**Release Binaries:** `target/release/openqc.exe` (`5,017,088` bytes), `target/release/openqc-gui.exe` (`18,428,928` bytes)  
**Host Environment:** Windows 11 x64 (`10.0.26300.0`), AMD Ryzen 5 5600H (12 logical CPUs), NVIDIA GeForce RTX 3050 Laptop GPU (`sm_86`, GA107, 16 SMs, 4095 MiB VRAM, CUDA 13.5 UMD), AMD Radeon(TM) Graphics iGPU (Vulkan 1.3.260, `FP64: false`)

---

## 1. IEEE-754 FP64 DGEMM Parity & Kernel Timings (`openqc benchmark`)

| Matrix Size | CPU (`faer` AVX2, 12 threads) | CUDA (`nvcuda.dll` PTX 7.0 `dgemm_tiled16_f64`) | Max Elementwise Error | Notes |
|---|---|---|---|---|
| `128 x 128` | `1.46 ms` | `0.84 ms` | `0.000e0` | Single-launch tiled FP64 DGEMM after context/PTX warmup |
| `256 x 256` | `0.49 ms` | `2.04 ms` | `0.000e0` | GA107 1:64 FP64 cap vs L3-resident AVX2 `faer` |
| `512 x 512` | `2.84 ms` | `10.71 ms` | `0.000e0` | Consumer Ampere FP64 ratio (1:64) limits single-GPU FP64 throughput |

> **Engineering Note:** OpenQC-RS enforces exact IEEE-754 `f64` precision across CPU and CUDA paths (`max|C_gpu - C_cpu| = 0.000e0`). Consumer GA107 hardware intentionally throttles FP64 throughput to 1:64 of FP32; real FP64 wall-clock speedups require uncapped datacenter FP64 GPUs (`A100`, `H100`, `MI250`) plus future batched 2e-ERI and DFT grid CUDA kernels.

---

## 2. End-to-End Electronic Structure Wall-Clock Timings (`openqc run`)

Measured end-to-end CLI execution including `.gjf` parsing, Schwarz-screened direct SCF / `UltraFine (99,590)` DFT quadrature, property analysis, and `.log` generation:

| Calculation | Backend | Measured Wall Time |
|---|---|---|
| `H2O` `RHF/6-31G(d)` `SP` (19 AOs) | CPU (`CpuReference`) | `177.7 ms` |
| `H2O` `RHF/6-31G(d)` `SP` (19 AOs) | CUDA (`RTX 3050 Laptop`) | `1675.5 ms` *(includes cold CUDA context + PTX JIT)* |
| `H2O` `B3LYP/6-31G(d)` `SP` (`UltraFine`) | CPU (`CpuReference`) | `1251.8 ms` |
| `H2O` `B3LYP/6-31G(d)` `Opt` | CPU (`CpuReference`) | `10785.9 ms` (`10.79 s`) |
| `C6H6` `RHF/STO-3G` `SP` (36 AOs) | CPU (`CpuReference`) | `4766.9 ms` (`4.77 s`) |

---

## 3. Reproducibility Commands

```powershell
.\target\release\openqc.exe capabilities
.\target\release\openqc.exe benchmark --size 128
.\target\release\openqc.exe benchmark --size 256
.\target\release\openqc.exe benchmark --size 512
python scripts\validate_against_pyscf.py
```
