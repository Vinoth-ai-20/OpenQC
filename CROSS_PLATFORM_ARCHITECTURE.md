# Cross-Platform Architecture Plan

**Target Matrix:**
- **Operating Systems:** Windows (x86_64/AMD64, ARM64), Linux (x86_64/AMD64, AArch64), macOS (Intel x86_64, Apple Silicon ARM64).

---

## 1. Platform Abstraction Boundaries

1. **Pure-Rust Core Default (`default` features):**
   - `faer` + `rayon` + `pulp` provide high-performance pure-Rust linear algebra and SIMD (`AVX2`, `AVX-512`, `NEON`) across **all** 3 OSes and both `x86_64` and `aarch64` with **zero C/Fortran toolchain required** (`cargo build` works out of the box on Windows MSVC, Linux GCC/Clang, and macOS).
2. **Optional C/Fortran Accelerated Features (Feature-Gated):**
   - `libcint`, `libxc`, and system BLAS/LAPACK (`Accelerate.framework` on macOS, `OpenBLAS` on Linux/Windows, `MKL` optional) are guarded behind Cargo feature flags (`--features libcint-sys`, `--features libxc-sys`, `--features system-blas`) so cross-compilation and contributor onboarding never break if `cmake` or a C compiler is missing.
3. **Filesystem & Process Semantics:**
   - **Paths:** Always `std::path::PathBuf`; handle Windows backslashes, UNC paths, and case-insensitivity vs. Linux case-sensitivity.
   - **Scratch Files:** Configurable via `--scratch-dir`, `OPENQC_SCRDIR`, or `%Mem` / Link 0; use `.skr` or `.tmp` scratch extensions (avoiding `.scr` Windows screensaver/antivirus false positives noted in G09 D.01 release notes!).
   - **Cancellation:** Windows Job Objects / `CTRL_BREAK_EVENT` vs. Unix `SIGTERM` / process groups (`nix`/`libc`), matching `GaussView-OSS/crates/job-manager`.
   - **Dynamic Libraries (`.dll` / `.so` / `.dylib`):** GPU backends (`nvcuda.dll` / `libcuda.so`, `vulkan-1.dll` / `libvulkan.so.1`) are loaded **dynamically at runtime** (`libloading`) so a binary compiled with GPU support still runs cleanly on CPU-only machines without missing-DLL startup crashes!

---

## 2. Platform-Specific Risks & Mitigations

| Platform | Specific Risk | Mitigation |
|---|---|---|
| **Windows (x86_64 / ARM64)** | Building C deps (`libcint`, `libxc`, `OpenBLAS`) without `cmake`/MSYS2; WDDM TDR timeout (~2 s GPU kernel watchdog); `.scr` antivirus flags. | Default pure-Rust build (`faer`); chunk GPU kernels < 200 ms to avoid WDDM TDR reset; never use `.scr` suffix. |
| **Linux (x86_64 / AArch64)** | Glibc version skew across distros; NUMA memory placement on dual-socket servers; multi-GPU CUDA/ROCm driver mismatches. | Build releases against `manylinux` / static musl (CPU-only) or dynamic CUDA driver loading; NUMA-aware thread pinning (`hwloc` optional). |
| **macOS (Apple Silicon)** | **No FP64 in Metal shaders**; `OpenBLAS` conflicts with `Accelerate`; code-signing/notarization for distributed binaries. | Use Apple `Accelerate` (`veclib` BLAS/LAPACK) + NEON SIMD for FP64; disable Metal FP64 compute; document ad-hoc/Developer ID signing. |

---

## 3. Reproducible Cross-Platform CI Matrix

- `ubuntu-latest` (`x86_64-unknown-linux-gnu`): Full test + `cargo clippy` + PySCF cross-validation.
- `windows-latest` (`x86_64-pc-windows-msvc`): Full unit/integration test + `Molecular-Workbench` adapter check.
- `macos-latest` (`aarch64-apple-darwin`): Full pure-Rust test + Accelerate check.
- Weekly / self-hosted GPU runner: CUDA & Vulkan CPU/GPU parity tests.
