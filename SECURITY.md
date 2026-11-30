# Security Policy & Threat Model

## 1. Threat Surface

Because `OpenQC-RS` parses external chemical input decks (`.gjf`, `.com`), JSON-RPC 2.0 stdio streams, and checkpoint files (`.ochk`), and loads native OS GPU driver shared libraries (`nvcuda.dll`/`libcuda.so.1`, `vulkan-1.dll`/`libvulkan.so.1`), its key security boundaries are:

1. **Input Deck & JSON-RPC Parsing:**
   - Reject malformed geometries, NaN/Inf coordinates, spin-parity violations, and unsupported route keywords deterministically before running SCF kernels.
   - Confine JSON-RPC file writes (`work_dir`, `--log`, `--fchk`, `--ochk`, `--out`) to explicit user/caller paths without shell invocation (`sh -c` / `cmd /C` are never used).
2. **Dynamic GPU Driver Probing (`compute-backend`):**
   - Runtime OS library loading (`LoadLibraryA`/`dlopen`) resolves only documented system driver entry points (`nvcuda.dll`, `vulkan-1.dll`) with verified pointer bounds and explicit device error checking.
3. **Licensing & Clean-Room Boundary:**
   - Strictly dual-licensed `MIT OR Apache-2.0`. No `GPL`, `LGPL`, or proprietary third-party code may enter the dependency graph (`deny.toml`).
4. **Scientific Accuracy Safeguards:**
   - Never silently fall back from FP64 to FP32 in electronic structure eigensolvers or ERIs; CUDA/Vulkan devices without `supports_fp64` are excluded from FP64 compute dispatch.

## 2. Reporting Vulnerabilities

Please report security issues privately through the repository maintainer security contact before public disclosure.
