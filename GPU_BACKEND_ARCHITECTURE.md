# GPU and Hardware Acceleration Architecture

**Principle:** CPU FP64 is always the **trusted reference implementation**. GPU acceleration is capability-negotiated, precision-validated, and introduced **only in Phase 5** after CPU reference correctness is proven.

---

## 1. Hardware Reality Check (Why One Size Fails)

| GPU Class | Example Hardware | FP64 : FP32 Ratio | VRAM / Bandwidth | Scientific Suitability |
|---|---|---|---|---|
| **Datacenter Compute** | NVIDIA Tesla P100, V100, A100, H100; AMD MI100/MI250 | **1:2** (native Tensor/FP64) | 16–80 GB HBM2/HBM2e (900–2000+ GB/s) | **Ideal** for full FP64 ERI Fock builds, RI-JK, DFT grids, CCSD(T) `DGEMM` |
| **Consumer NVIDIA (GeForce)** | GTX 10/16, RTX 20/30/40/50 (including local **RTX 3050 Laptop GPU, 4 GiB**) | **1:64** (throttled FP64) | 4–24 GB GDDR6 | Good for kernel dev, FP64 small jobs, DFT grid eval / screening; large FP64 often **slower** than fast multicore AVX2/AVX-512 CPU! |
| **NVIDIA Workstation** | Quadro GV100 / RTX A6000 | GV100 **1:2**; RTX A6000 **1:64** | 32–48 GB | Architecture-dependent (`SM` check required, not just marketing name!) |
| **AMD Consumer / Integrated** | Radeon RX / Ryzen Vega iGPU | 1:16 to 1:64 (or emulated) | Shared / 8–24 GB | Vulkan/HIP compute for screening or FP32 visualization; CPU fallback for heavy FP64 |
| **Intel Arc / Integrated** | Intel Arc / UHD / Xe | Limited / emulated FP64 | Shared / 8–16 GB | Vulkan / SYCL; CPU fallback when native `shaderFloat64` absent |
| **Apple Silicon** | M1 / M2 / M3 / M4 (Metal) | **No hardware FP64 in Metal shaders** | Unified Memory (high BW) | **Critical finding:** Metal does **not** natively support `double` (`f64`) in compute shaders! Use CPU AMX/Accelerate + NEON for FP64, Metal only for verified FP32 pre-screening or cube rendering. |

---

## 2. Capability-Based Backend Selection

At startup (`ComputeDevice::discover()`), the engine probes available devices and builds a `DeviceCapabilityProfile`:

```text
DeviceCapabilityProfile {
    backend_kind: Cpu | Cuda | Hip | Vulkan | Metal,
    device_name: String,
    vram_bytes: u64,
    supports_fp64: bool,
    fp64_to_fp32_ratio: f32,      // measured or lookup by SM/arch
    memory_bandwidth_gbps: f32,
    pcie_transfer_cost_score: f32,
}
```

### Dispatch Decision Rules

1. **FP64 Gate:** Never dispatch an FP64-required kernel to a backend where `supports_fp64 == false` (e.g., Metal or Vulkan without `VK_KHR_shader_float64` / `shaderFloat64`).
2. **Roofline / Break-Even Gate:** For small molecules ($N_{\text{basis}} < 150$) or throttled 1:64 consumer GPUs (like RTX 3050 Laptop 4 GiB), a micro-benchmark or cost model compares estimated CPU time vs. GPU compute + host↔device copy time. If CPU wins, **auto-select CPU** (user can override via `--force-gpu` for testing/benchmarking).
3. **VRAM Budget Gate:** Query free VRAM before allocation. If density fitting $(P|\mu\nu)$ or ERI buffers exceed `0.8 * free_vram`, automatically tile into VRAM batches or fall back to out-of-core / CPU.

---

## 3. Compute Backends Evaluation

| Backend | Rust Crate(s) | OS Scope | FP64 Support | Priority |
|---|---|---|---|---|
| **CPU Reference** | `rayon`, `faer`, `pulp` (SIMD) | Windows, Linux, macOS | Native IEEE-754 `f64` | **Phase 2–3 (Always On)** |
| **CUDA** | `cudarc` (`MIT OR Apache-2.0`) + NVRTC / cuBLAS | Linux, Windows (NVIDIA) | Full native `double` | **Phase 5a (First GPU target)** |
| **Vulkan Compute** | `ash` (`MIT OR Apache-2.0`) or `wgpu` w/ `SHADER_F64` | Windows, Linux, (MoltenVK*) | Optional (`shaderFloat64`) | **Phase 5b (Cross-vendor)** |
| **HIP / ROCm** | Custom thin `hip-sys` / `rocblas` FFI | Linux (primary), Windows | Full on Instinct CDNA | **Phase 5c (AMD HPC)** |
| **Metal** | `metal` / `wgpu` | macOS (Apple Silicon) | **Absent in MSL** (`f32` only) | **CPU Accelerate/NEON for FP64** |

*\*Note on `cubecl`: Promising unified Rust GPU kernel compiler (`MIT OR Apache-2.0`), worth prototyping in Phase 5 for shared kernels, but explicit `cudarc` + custom CUDA kernels give far tighter control over shared-memory ERI contraction and cuBLAS `DGEMM`.*

---

## 4. Workload-Specific Acceleration Plan (Question F)

1. **First GPU Target — Dense Linear Algebra (`DGEMM`, `DSYEVD`):** Matrix-matrix products in RI-MP2, CCSD, Fock DIIS, and large-basis diagonalization via cuBLAS / rocBLAS. Zero custom physics-kernel risk; trivial CPU/GPU parity check.
2. **Second GPU Target — DFT XC Quadrature:** Evaluate $\phi_\mu(\mathbf{r}_g)$, $\nabla\phi_\mu$, $\rho(\mathbf{r}_g)$, and accumulate $V^{\text{xc}}_{\mu\nu}$ over batched grid blocks ($N_{\text{batch}} \approx 1024$ points). High arithmetic intensity, minimal branching.
3. **Third GPU Target — Integral-Direct Schwarz-Screened ERI ($J$/$K$):** Group shell quartets by angular momentum class `(ss|ss)`, `(ps|ss)`, ..., `(dd|dd)` into homogeneous warp-friendly bins (avoiding warp divergence!) and contract directly into $J/K$.
4. **CPU/GPU Parity Verification:** Every GPU test in CI runs side-by-side against CPU FP64 and asserts $|\Delta E| < 10^{-10}\ E_h$ and $|\Delta F_{\max}| < 10^{-10}$.
