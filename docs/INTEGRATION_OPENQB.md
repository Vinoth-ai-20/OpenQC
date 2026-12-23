# OpenQB Integration Guide

This document describes what OpenQB (the companion frontend repository) should consume from OpenQC.

## Live Progress Events (`openqc --rpc`)

Subscribe to JSON-RPC notification `event.progress` (see [docs/PROGRESS_PROTOCOL.md](PROGRESS_PROTOCOL.md)):

- Render a determinate progress bar when `fraction` is non-null (`0.0..=1.0`), and an indeterminate/animated bar with `message` when `fraction` is `null`.
- Display `stage`, `stage_index/stage_count`, `index/total`, and formatted `eta_secs` (`~HH:MM:SS`).
- Show `"Idle"` only when no job is running.

## Results & Plotting (`<job>.results.json`)

Load `<job>.results.json` (`schema_version: 1`, see [docs/RESULTS_SCHEMA.md](RESULTS_SCHEMA.md)) instead of parsing `.log` text:

- **IR / Raman spectra:** `payload.frequencies` and `payload.raman.modes`.
- **Optimization trajectory:** `payload.opt_steps` (energies, forces, geometries).
- **Scan / IRC reaction paths:** `payload.scan.points` (`parameter_values_au`, `energy_ha`, `coords_bohr`) and `payload.irc.points` (`reaction_coord_amu_sqrt_bohr`, `energy_ha`, `coords_bohr`).
- **NMR / ESP:** `payload.nmr.atom_shieldings` and `payload.esp_charges.atomic_charges`.
- **Telemetry & cost estimation:** `telemetry` (or `<job>.telemetry.json`), passed directly to `openqc cost-estimate <telemetry.json> --prices prices.toml`.
