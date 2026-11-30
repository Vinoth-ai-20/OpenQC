# Environment, Hardware, Toolchain, and MCP Verification Audit

**Audit Date:** 2026-11-30  
**Workspace:** `D:\Projects\Gaussian16-OSS`  
**Methodology:** Direct command execution, registry queries, `nvidia-smi`, `vulkaninfo`, and REA MCP session diagnostics (`binary_session`, `inspect_analysis_settings`, and permitted test-target checks).

---

## 1. Host OS, CPU, GPU, and Toolchain Inventory

| Component | Observed Value | Evidence / Source | Confidence |
|---|---|---|---|
| **Operating System** | Microsoft Windows NT `10.0.26300.0` (Windows 11 x64) | `[System.Environment]::OSVersion` | High (Observed) |
| **CPU** | AMD Ryzen 5 5600H with Radeon Graphics (`AMD64 Family 25 Model 80 Stepping 0`) | Registry `CentralProcessor\0` + `$env:PROCESSOR_IDENTIFIER` | High (Observed) |
| **Logical CPUs** | 12 logical processors (6 physical cores / SMT) | `[Environment]::ProcessorCount` | High (Observed) |
| **Discrete GPU** | NVIDIA GeForce RTX 3050 Laptop GPU, 4096 MiB VRAM, WDDM, Driver `621.40`, CUDA UMD `13.5` | `nvidia-smi` | High (Observed) |
| **Integrated GPU** | AMD Radeon(TM) Graphics (Vega) | Registry Display Class `\0000` | High (Observed) |
| **Vulkan Runtime** | Vulkan Instance `1.4.357` (20 instance extensions) | `vulkaninfo --summary` | High (Observed) |
| **CUDA Toolkit (`nvcc`)** | Not found on `PATH`; `C:\Program Files\NVIDIA GPU Computing Toolkit` not present | `nvcc --version` + `Get-ChildItem` | High (Observed) |
| **Rust Toolchain** | `rustc 1.100.0 (0ef1bc386 2026-11-09)`, `cargo 1.100.0 (3acc79c0c 2026-11-05)`, `stable-x86_64-pc-windows-msvc` | `rustc --version`, `cargo --version`, `rustup toolchain list` | High (Observed) |
| **Python / Git / CMake** | `Python 3.15.2`, `git 2.56.1.windows.1`, `cmake` not on `PATH` | CLI checks | High (Observed) |
| **Java Runtime** | Eclipse Adoptium JDK `25.0.5.10002-hotspot` (`java.exe`) | REA `binary_session` diagnostics | High (Observed) |

> **Architectural Implication (RTX 3050 Laptop GPU):**  
> The local NVIDIA RTX 3050 Laptop GPU is an Ampere consumer GPU with **4 GiB VRAM** and hardware FP64 throughput throttled to **1:64** relative to FP32. It is valuable for developing and testing CUDA/Vulkan kernels, memory staging, and small mixed-precision experiments, but **not** representative of datacenter FP64 throughput (Tesla P100/V100/A100). This directly motivates our capability-based GPU dispatch and CPU-authoritative FP64 reference design.

---

## 2. Connected MCP Servers & REA MCP Verification (Section 4.1)

### 2.1 Connected MCP Servers
- Inspection of `C:\Users\vinoth\.gemini\antigravity\mcp\` shows **one** configured MCP server directory: **`rea`**.
- **REA Server Identity** (observed via `binary_session` with `detail: "complete"`, `refresh_candidates: true`):
  - Package: `rea-agents` version `6.10.1`
  - MCP Protocol Version: `2026-07-28`
  - Client: `antigravity-client v1.0.0`
  - Exposed Surface: **263 MCP tools**, **204 CLI commands**, **6 MCP prompts** (`tools_sha256`: `ce195f28c7f286af9ee1a4174e5a9d54eda490e95a913c48592316740bd34bf1`).

### 2.2 Available REA Tool Groups & Schemas
Target-free static/PE/artifact tools verified as **available** in this Windows session include:
- `binary_session`, `open_binary`, `close_binary`, `reset_investigation`, `inspect_analysis_settings`, `update_analysis_settings`
- `inspect_pe_certificates`, `inspect_pe_resources`, `inspect_pe_load_config`, `inspect_pe_imports`, `inspect_binary_hardening`, `inspect_native_exports`, `inspect_native_initializers`, `inspect_byte_entropy`
- `inspect_managed_artifact`, `inspect_managed_members`, `inspect_managed_native_boundaries`
- `inspect_with_objdump`, `inspect_rust_binary`, `inspect_go_binary`, `inspect_gpu_code_objects`, `inspect_model_artifact`

Host-restricted / unavailable tool groups on this Windows host include:
- Linux-only tools (`inspect_binary_layout`, `inspect_recorded_crash`, `capture_process_scenario`, `inspect_firmware_regions`, `extract_firmware`, `start_gdb_session`) → `unsupported_host`
- macOS-only tools (`inspect_macho`, `inspect_plist`, `inspect_signature`, `demangle_swift`, `hopper` provider) → `unsupported_host`
- Unconfigured external providers (`ida`, `kuna`, `jeb`, `jadx`, `adb`, `apktool`, `wabt`) → `not_configured` / `provider_missing`

### 2.3 Ghidra Availability & REA-to-Ghidra Provider Configuration
- **Ghidra Status in REA:** `unavailable` (`availability.code: "not_configured"`).
- **Exact Diagnostic Message:** `"Set GHIDRA_INSTALL_DIR to an extracted Ghidra 12.x (>=12.2) release directory."`
- **Observed Checks:**
  - `configuration`: `ok: false` (`GHIDRA_INSTALL_DIR is not set`)
  - `platform`: `ok: true` (`win32`), `architecture`: `ok: true` (`x64`)
  - `installation` / `version` / `headless` / `native_decompiler`: `ok: false` (`executable_missing` / `version_unresolved`)
  - `java_home`: `C:\Program Files\Eclipse Adoptium\jdk-25.0.5.10002-hotspot\` (detected)
- **Local Directory Check:** `$env:GHIDRA_INSTALL_DIR` is empty; no `*Ghidra*` directory exists in `C:\Program Files`.
- **Database Mutation Policy:** Even when configured on Windows (`Windows Ghidra P0`), REA notes `annotate_native_function`, `set_address_name`, and `set_addresses_names` are disabled (`unsupported_host: "Windows Ghidra P0 does not admit database mutation"`).

### 2.4 Permitted Test-Target Verification
To verify live REA MCP functionality without touching proprietary targets, we tested target-free PE inspection on the standard Windows system utility `C:\Windows\System32\where.exe`:
- **`inspect_binary_hardening` on `where.exe`:**
  - Result: **Succeeded** (`evidence_id: ev_f4bc11a1...`, `bytes: 65536`, `sha256: f51fab8041e5023d7290b540a2106f051ef0bd2bc3443c9daf318628b560fa29`).
  - Confirmed PE32+ (`x86_64`, 64-bit, `machine: 34404`), `dynamic_base: enabled`, `high_entropy_va: enabled`, `nx_compat: enabled`, `guard_cf: enabled`, `cfg_instrumented: enabled`.
- **`inspect_pe_imports` on `where.exe`:**
  - Result: **Succeeded** (returned complete DLL/function import inventory and `pefile`-compatible imphash).

---

## 3. Sibling Workspace Discovery (`D:\Projects`)

Checking the immediate parent directory `D:\Projects` revealed:
- `D:\Projects\Gaussian16-OSS` — Current workspace (contains `Setup.exe` and `rel_notes_g09_d01.pdf`).
- `D:\Projects\GaussView-OSS` — **Actual Molecular-Workbench project!** (`README.md` title: `# GaussView-OSS: Open-Source Molecular Workbench`, binary `molecular-workbench`, MIT license, Rust edition 2024, 22 crates).
- `D:\Projects\Gaussian Scratch` — Scratch directory.
- `D:\Projects\phylon` — Separate artificial-life Rust project (not related to quantum chemistry).

---

## 4. Assumptions & Unresolved Questions

- **Assumption:** Windows will remain the primary development host, with CI/CD handling Linux x86_64 and macOS validation.
- **Unresolved:**
  1. Whether the user intends to install Ghidra (`>=12.2`) and set `GHIDRA_INSTALL_DIR` later (not needed unless authorized native inspection of a permitted binary is ever requested).
  2. Whether the NVIDIA CUDA Toolkit (`nvcc`) and `cmake` (for building C libraries such as `libcint` / `libxc` via MSVC/LLVM) will be installed on this workstation before Phases 2 and 5.
