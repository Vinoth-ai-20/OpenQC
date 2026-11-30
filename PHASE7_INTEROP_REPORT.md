# Phase 7: Gaussian / GaussView Format Interoperability Report

**Date:** 2026-11-30  
**Scope:** Automated round-trip verification of `.gjf`, `.fchk`, `.cub`, and `.log` interoperability across **OpenQC-RS** ([D:\Projects\Gaussian16-OSS](file:///D:/Projects/Gaussian16-OSS)), **Molecular-Workbench** ([D:\Projects\GaussView-OSS](file:///D:/Projects/GaussView-OSS)), and official Gaussian reference artifacts in [D:\Projects\GaussView-OSS\Sample Files](file:///D:/Projects/GaussView-OSS/Sample%20Files).

---

## 1. Host Tooling & Binary Execution Boundary

| Item | Observed State | Audit Handling |
|---|---|---|
| `C:\G16W`, `C:\G09W` | Directories exist on disk (`Test-Path == True`) | Not accessed or executed (`gview`, `g16`, `g09`, `formchk`, `cubegen` absent from `PATH`; outside workspace sandbox without explicit GUI validation authorization) |
| `Setup.exe`, `GaussView_6.0.16_win64.exe` | Installer executables present in project directories | Never executed, extracted, or modified per legal/research rules |
| Official Gaussian Reference Samples | Present in `D:\Projects\GaussView-OSS\Sample Files\` (`test0000.gjf`, `methanols0.fchk`, `test0257-ref.cube`, `anisoles0.out`, `test0000.log.gz`) | Verified via automated structural and round-trip tests |

---

## 2. Verified Interoperability Matrix

### A. Gaussian Input (`.gjf` / `.com`)

| Path / Direction | Status | Exact Verification & Observations |
|---|---|---|
| `GaussView-OSS` (`GaussianJobSpec::render_gjf` via `OpenQcEngine`) -> `OpenQC-RS` (`input-parser::parse_gjf`) | **VERIFIED** | Verified for Cartesian routes (`#P Opt Freq HF/STO-3G`, comma-delimited tokens outside parentheses like `#P Opt, B3LYP/6-31G(d), EmpiricalDispersion=GD3BJ, SCRF=(CPCM,Solvent=Water)`), `%mem`, `%nprocshared`, and spin/charge blocks. |
| Official `Sample Files/test0000.gjf` -> `GaussView-OSS` (`gaussian-io`) | **VERIFIED** | `parse_sample_test0000_gjf` passes (Link 0/route, title, Z-matrix expansion). |
| Official `Sample Files/test0000.gjf` (Z-matrix + `punch=archive`) -> `OpenQC-RS` (`input-parser`) | **VERIFIED (Fail-Fast Boundary)** | `OpenQC-RS` rejects symbolic/internal Z-matrix blocks and unsupported keywords (`punch=archive`, `trakio`, `scf=conventional`) with explicit diagnostics (`route_parser_handles_gaussian_comma_separators_and_fails_fast_on_zmatrix`). `GaussView-OSS` resolves Z-matrices into Cartesian `.gjf` decks cleanly before submitting to `OpenQcEngine`. |

### B. Formatted Checkpoint (`.fchk`)

| Path / Direction | Status | Exact Verification & Observations |
|---|---|---|
| Official `Sample Files/methanols0.fchk` -> `GaussView-OSS` (`gaussian-output-parser::parse_fchk_file`, `MoDiagram`, `vibration-viewer`) | **VERIFIED** | Verified in `parse_sample_methanol_fchk`, `mo_diagram_from_methanol_fchk`, and `isotopologue_hessian_matches_fchk_and_shifts_deuterium`. |
| `OpenQC-RS` (`format_fchk`, `format_fchk_uhf`, `format_fchk_rohf`, `format_fchk_dft`, `append_fchk_gradient_section`, `append_fchk_freq_section`) -> Strict Gaussian Header Grammar | **VERIFIED** | Verified in `fchk_and_cube_conform_to_gaussian_column_and_shell_conventions`: byte column 43 `'I'`/`'R'` type placement on all scalar/array headers, `Pure/Cartesian d shells` (`1` for Cartesian `6d`, `0` for spherical `5d`), `Pure/Cartesian f shells`, `Integer atomic weights`, `Cartesian Gradient`, `Cartesian Force Constants`, `Number of Normal Modes`, `Vib-AtMass`, `14 * n_modes` `Vib-E2`, `Vib-Modes`, and `Spin SCF Density`. |
| `OpenQC-RS` (`Opt+Freq` `.fchk`) -> `GaussView-OSS` (`parse_fchk_file` -> `MoDiagram::from_fchk` + `recalculate_isotopologue_modes` on $\text{D}_2\text{O}$) | **VERIFIED** | Verified live in `app-shell::openqc_phase6_e2e` (`> 500 cm^-1` isotopic $\text{O-H} \to \text{O-D}$ stretch shift computed solely from OpenQC's `.fchk` `Cartesian Force Constants`). |

### C. Volumetric Cube (`.cub` / `.cube`)

| Path / Direction | Status | Exact Verification & Observations |
|---|---|---|
| Official `Sample Files/test0257-ref.cube` -> `GaussView-OSS` (`volumetric-data::VolumetricGrid::from_file` -> `to_cube_string` -> reload) | **VERIFIED** | `parse_sample_cube_and_roundtrip` passes. |
| `OpenQC-RS` (`openqc cube`, `Density`, `SpinDensity`, `MolecularOrbital` HOMO/LUMO/`mo=N`) -> Strict Gaussian Cube Format -> `GaussView-OSS` | **VERIFIED** | Verified in `phase7_interop` (`NATOMS > 0` density cube integrating to $10\ e^-$ on `H2O`, negative `NATOMS` MO cube with `1  MO_ID` header line) and `openqc_phase6_e2e` (`.ochk` -> `run_openqc_cube` -> `VolumetricGrid::from_file`). |
| Electrostatic Potential Cube (`Potential=SCF`) | **UNSUPPORTED / DOCUMENTED** | `OpenQC-RS` returns explicit error for `PotentialScf` cube requests; density, spin density, and arbitrary orbital cubes are supported. |

### D. Output Logs (`.log` / `.out`)

| Path / Direction | Status | Exact Verification & Observations |
|---|---|---|
| Official `Sample Files/anisoles0.out`, `test0000.log.gz` -> `GaussView-OSS` (`parse_log_file`) | **VERIFIED** | 42 harmonic + 42 anharmonic modes, multi-frame trajectory, and dipole vectors parsed (`gaussian-output-parser` tests). |
| `OpenQC-RS` (`RHF`, `UHF`, `ROHF`, `DFT`, `Opt`, `Freq`, `CIS`, `TD-DFT`) `.log` -> `GaussView-OSS` (`parse_log_file`) | **VERIFIED** | Verified parsing `Input orientation:`, `Standard orientation:`, `SCF Done:`, `Maximum Force` / `RMS     Force`, `Mulliken charges:`, `Dipole moment (field-independent basis, Debye):`, 3-column `Harmonic frequencies (cm**-1)` with displacement vectors, and `Normal termination of OpenQC-RS.` in `openqc_phase6_e2e` & `phase7_interop`. |

---

## 3. Explicitly Unverified Paths (Manual Check Required If Desired)

1. **Live Licensed GaussView 6 Desktop GUI (`gview.exe` / `gvieww.exe` in `C:\G16W`):** Not launched or tested programmatically (GUI process execution outside the workspace boundary was skipped; only structural conformance against official Gaussian 09/16 sample files and `GaussView-OSS` parsers was verified). To test visually in licensed GaussView 6 manually:
   ```text
   openqc.exe run sample.gjf --log sample.log --fchk sample.fchk --ochk sample.ochk
   openqc.exe cube --ochk sample.ochk --kind homo --out sample_homo.cub --grid medium
   ```
   Then open `sample.fchk`, `sample.log`, and `sample_homo.cub` inside licensed GaussView 6 (`File -> Open` / `Results -> Surfaces/Contours` / `Vibrations`).
2. **External `formchk` / `cubegen` Subprocess Round-Trips (`run_formchk` / `run_cubegen`):** Argument builders are unit-tested; live execution against proprietary `formchk.exe` / `cubegen.exe` was not performed because those binaries were not configured in user preferences or `PATH`.
3. **Binary `.chk` Compatibility:** Intentionally unimplemented in `OpenQC-RS`; `.ochk` (JSON) and `.fchk` (ASCII formatted checkpoint) serve as open portable interchange formats.
