# Molecular-Workbench Integration Architecture

**Verified Frontend Location:** `D:\Projects\GaussView-OSS` (`GaussView-OSS: Open-Source Molecular Workbench`, MIT-licensed, Rust edition 2024, 22 workspace crates).  
**Rule Compliance:** Read-only inspection only; **zero** edits made to `D:\Projects\GaussView-OSS` pending user approval of this integration plan.

---

## 1. Observed Architecture of `Molecular-Workbench` (`D:\Projects\GaussView-OSS`)

From direct inspection of [Cargo.toml](file:///D:/Projects/GaussView-OSS/Cargo.toml), [EXTERNAL_ENGINE_INTEGRATION.md](file:///D:/Projects/GaussView-OSS/EXTERNAL_ENGINE_INTEGRATION.md), [crates/external-engine-adapter/src/lib.rs](file:///D:/Projects/GaussView-OSS/crates/external-engine-adapter/src/lib.rs), [crates/gaussian-output-parser/src/fchk.rs](file:///D:/Projects/GaussView-OSS/crates/gaussian-output-parser/src/fchk.rs), and [crates/job-manager/src/lib.rs](file:///D:/Projects/GaussView-OSS/crates/job-manager/src/lib.rs):
- **Frontend UI:** `eframe` + `egui_dock` + `wgpu` (`molecular-workbench` binary).
- **Input AST:** `gaussian-io::GaussianJobSpec` generates `.gjf` inputs from a typed UI dialog.
- **Engine Trait:** `external-engine-adapter::ComputationalEngine`:
  ```rust
  pub trait ComputationalEngine: Send + Sync {
      fn id(&self) -> &'static str;
      fn display_name(&self) -> &'static str;
      fn probe_installation(&self, cfg: &ExternalEnginePreferences) -> EngineStatus;
      fn generate_input(&self, spec: &GaussianJobSpec, group: &MoleculeGroup, stem: &str) -> Result<GeneratedInput, AdapterError>;
      fn prepare_command(&self, cfg: &ExternalEnginePreferences, work_dir: &Path, input_path: &Path, output_log: &Path) -> Result<PreparedCommand, AdapterError>;
  }
  ```
- **Job Supervisor (`job-manager`):** Spawns subprocesses, captures stdout/stderr to `stdout_log_path`, live-tails `.log` for SCF energies, and performs process-tree cancellation.
- **Output Parsers (`gaussian-output-parser`, `volumetric-data`):** Reads `.log`/`.out`, `.fchk`/`.fch`, and `.cub`/`.cube`.

---

## 2. Two-Stage Integration Design

To integrate `OpenQC-RS` without forcing `Molecular-Workbench` to embed quantum chemistry math or lose standalone stability:

### Stage A: Drop-In External Subprocess Adapter (Zero Protocol Risk, Matches Existing `JobManager`)
1. `OpenQC-RS` provides the `openqc` CLI binary accepting standard `.gjf` input:
   ```bash
   openqc run job.gjf --log job.log --fchk job.fchk --chk job.ochk --json-events job.events.jsonl
   ```
   plus subcommands for volumetric grids (`openqc cube --fchk job.fchk --kind mo=homo --out homo.cub`) and capability probing (`openqc capabilities --json`).
2. In Phase 6 (after approval), `GaussView-OSS` adds an `OpenQcEngine` implementation of `ComputationalEngine` (`id = "openqc-rs"`) and a `openqc_executable: Option<PathBuf>` field in `ExternalEnginePreferences`.
3. **Graceful Degradation:** If `openqc` is not installed or unconfigured, `probe_installation` returns `EngineStatus::NotConfigured` / `MissingExecutable`, keeping `Molecular-Workbench` 100% functional with clear setup instructions!

### Stage B: Structured JSON-RPC 2.0 over `stdin`/`stdout` (NDJSON Streaming Interface)
For richer real-time feedback (live SCF convergence curves, orbital preview, progress bars, clean cancellation, geometry step streaming without brittle `.log` regex scraping), `openqc --rpc` runs a line-delimited JSON-RPC 2.0 server over `stdio`:

#### Requests (`Molecular-Workbench` → `openqc --rpc`)
| Method | Parameters | Response |
|---|---|---|
| `engine.info` | `{}` | Engine version, supported methods/basis sets, detected CPU/GPU capabilities |
| `job.validate` | `{ "gjf_text": "..." }` or `{ "spec": {...} }` | `{ "valid": bool, "warnings": [...], "errors": [...], "estimated_basis_functions": N }` |
| `job.submit` | `{ "job_id": "...", "input": {...}, "work_dir": "...", "emit_fchk": true }` | `{ "accepted": true, "job_id": "..." }` |
| `job.cancel` | `{ "job_id": "..." }` | `{ "cancelled": true }` (cancels cleanly at next SCF/step boundary) |
| `job.result` | `{ "job_id": "..." }` | Structured summary: energies, orbitals, Mulliken charges, dipole, `.fchk`/`.log` paths |
| `cube.generate` | `{ "checkpoint_path": "...", "kind": "mo", "index": 5, "grid": "medium", "out_path": "..." }` | `{ "cube_path": "...", "dimensions": [nx, ny, nz] }` |

#### Streaming Notifications (`openqc --rpc` → `Molecular-Workbench`)
- `event.job_started`: `{ "job_id": "...", "backend": "cpu-rayon-fp64", "nbasis": 24 }`
- `event.scf_cycle`: `{ "job_id": "...", "step": 3, "energy_ha": -76.0214, "delta_e": -0.0041, "rms_dp": 1.2e-4, "diis_err": 3.5e-4 }`
- `event.opt_step`: `{ "job_id": "...", "step": 2, "energy_ha": ..., "max_force": ..., "coords_angstrom": [...] }`
- `event.job_finished`: `{ "job_id": "...", "status": "completed" | "failed" | "cancelled", "total_energy_ha": ..., "fchk_path": "..." }`

---

## 3. Contract Stability & Safety Rules
- **Versioned Protocol:** `"protocol_version": "1.0"`; breaking changes increment major version.
- **No Shared Memory / Unsafe IPC Required:** Plain UTF-8 JSON lines over `stdin`/`stdout` + standard files (`.fchk`, `.cub`, `.ochk`) keeps the engine crash-isolated from the GUI process.
- **Rust Library API:** `openqc-api` crate exposes the identical `JobRequest` / `JobEvent` / `JobResult` structs for callers that want in-process Rust embedding.
