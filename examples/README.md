# OpenQC Examples

Sample input decks and configuration templates for `openqc`:

- [`water_sp.gjf`](water_sp.gjf): Closed-shell `RHF/6-31G(d)` single-point calculation on water (used in smoke tests and documentation).
- [`prices.example.toml`](prices.example.toml): Placeholder pricing template for `openqc cost-estimate` (**not real cloud prices**).

## Quick Smoke Test

```bash
openqc run examples/water_sp.gjf --backend cpu --log water.log --timings-json water.timings.json
```
