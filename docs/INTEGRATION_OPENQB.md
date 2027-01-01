# OpenQB Integration Guide

This document describes what OpenQB (the companion frontend repository) should consume from OpenQC.

## Live Progress Events (`openqc --rpc`)

Subscribe to JSON-RPC notification `event.progress` (see [docs/PROGRESS_PROTOCOL.md](PROGRESS_PROTOCOL.md)):

- Render a determinate progress bar when `fraction` is non-null (`0.0..=1.0`), and an indeterminate/animated bar with `message` when `fraction` is `null`.
- Display `stage`, `stage_index/stage_count`, `index/total`, and formatted `eta_secs` (`~HH:MM:SS`).
- Show `"Idle"` only when no job is running.

## Results & Plotting (`<job>.results.json`)

Starting with OpenQC `0.3.0`, `<job>.results.json` defaults to **`schema_version: 2`**
(see [docs/RESULTS_SCHEMA.md](RESULTS_SCHEMA.md)), preserving `payload` and
embedding a valid QCSchema v1 `AtomicResult` under `qcschema_output`.
Pass `--results-schema 1` or set `OPENQC_RESULTS_SCHEMA=1` to keep the legacy
schema `1` layout during migration.

Fixture files for integration tests:

- Schema 1: [`examples/water_sp.results.schema1.json`](../examples/water_sp.results.schema1.json)
- Schema 2: [`examples/water_sp.results.schema2.json`](../examples/water_sp.results.schema2.json)
- QCSchema `AtomicInput`: [`examples/water_hf_sto3g.qcschema.json`](../examples/water_hf_sto3g.qcschema.json)

Load `<job>.results.json` instead of parsing `.log` text:

- **QCSchema summary (schema 2):** `qcschema_output.return_result`, `qcschema_output.properties`, `qcschema_output.molecule`, `qcschema_output.model`, `qcschema_output.success`.
- **IR / Raman spectra:** `payload.frequencies` and `payload.raman.modes`.
- **Optimization trajectory:** `payload.opt_steps` (energies, forces, geometries).
- **Scan / IRC reaction paths:** `payload.scan.points` (`parameter_values_au`, `energy_ha`, `coords_bohr`) and `payload.irc.points` (`reaction_coord_amu_sqrt_bohr`, `energy_ha`, `coords_bohr`).
- **NMR / ESP:** `payload.nmr.atom_shieldings` (plus `reference` and `shifts_ppm` when TMS referencing is enabled) and `payload.esp_charges.atomic_charges`.
- **Symmetry:** `symmetry` (schema 2 top-level) or `payload.symmetry`.
- **Telemetry & cost estimation:** `telemetry` (or `<job>.telemetry.json`), passed directly to `openqc cost-estimate <telemetry.json> --prices prices.toml`.

## Python & C ABI (`openqc-capi`)

External hosts can call OpenQC in-process via `crates/openqc-capi` (`cdylib`:
`openqc_version`, `openqc_capabilities`, `openqc_run_json`, `openqc_free_string`)
or the zero-dependency `ctypes` wrapper in `python/openqc`.
