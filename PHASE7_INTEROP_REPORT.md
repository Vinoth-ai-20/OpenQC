# Phase 7: Format Interoperability Report

**Scope:** Automated round-trip verification of `.gjf`, `.fchk`, `.cub`, and `.log` interoperability across **OpenQC** and **OpenQB** using self-contained OpenQC-generated example fixtures (`OpenQB/examples/`).

---

## 1. Verified Interoperability Matrix

### A. Input Decks (`.gjf` / `.com`)

- `OpenQB` (`GaussianJobSpec::render_gjf` via `OpenQcEngine`) -> `OpenQC` (`input-parser::parse_gjf`): **VERIFIED** for Cartesian routes, `%mem`, `%nprocshared`, and spin/charge blocks.
- `OpenQB/examples/water_sp.gjf` -> `OpenQB` (`gaussian-io::parse_gjf`): **VERIFIED** (`parse_example_water_sp_gjf`).

### B. Formatted Checkpoints (`.fchk`)

- `OpenQB/examples/water_freq.fchk` -> `OpenQB` (`gaussian-output-parser::parse_fchk_file`, `MoDiagram`, `vibration-viewer`): **VERIFIED** (`parse_example_water_freq_fchk`, `mo_diagram_from_water_fchk`, `isotopologue_hessian_matches_fchk_and_shifts_deuterium`).
- `OpenQC` (`Opt+Freq` `.fchk`) -> `OpenQB` (`parse_fchk_file` -> `MoDiagram::from_fchk` + `recalculate_isotopologue_modes` on $\text{D}_2\text{O}$): **VERIFIED** in `app-shell::openqc_phase6_e2e`.

### C. Volumetric Cubes (`.cub` / `.cube`)

- `OpenQB/examples/water_density.cube` -> `OpenQB` (`volumetric-data::VolumetricGrid::from_file` -> `to_cube_string` -> reload): **VERIFIED** (`parse_example_cube_and_roundtrip`).
- `OpenQC` (`openqc cube`, `Density`, `SpinDensity`, `MolecularOrbital`, `Potential=SCF`) -> `OpenQB`: **VERIFIED** (`phase7_interop`, `openqc_phase6_e2e`).

### D. Output Logs (`.log`)

- `OpenQB/examples/water_freq.log` & `water_opt.log.gz` -> `OpenQB` (`parse_log_file`): **VERIFIED** (`parse_example_water_freq_log`, `parse_example_water_opt_log_gz`).
- `OpenQC` (`RHF`, `UHF`, `ROHF`, `DFT`, `Opt`, `Freq`, `CIS`, `TD-DFT`) `.log` -> `OpenQB` (`parse_log_file`): **VERIFIED** in `openqc_phase6_e2e` and `phase7_interop`.
