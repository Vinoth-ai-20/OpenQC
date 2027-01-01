# OpenQC Examples

Sample input decks and configuration templates for `openqc`:

- [`water_sp.gjf`](water_sp.gjf): Closed-shell `RHF/6-31G(d)` single-point calculation on water (used in smoke tests and documentation).
- [`water_sp.results.schema1.json`](water_sp.results.schema1.json): Legacy results schema `1` fixture for OpenQB (`--results-schema 1`).
- [`water_sp.results.schema2.json`](water_sp.results.schema2.json): Default results schema `2` fixture (with embedded QCSchema `qcschema_output`).
- [`water_hf_sto3g.qcschema.json`](water_hf_sto3g.qcschema.json): Sample QCSchema v1 `AtomicInput` for `openqc run --qcschema`.
- [`prices.example.toml`](prices.example.toml): Placeholder pricing template for `openqc cost-estimate` (**not real cloud prices**).

## Quick Smoke Test

```bash
openqc run examples/water_sp.gjf --backend cpu --log water.log --timings-json water.timings.json
```
