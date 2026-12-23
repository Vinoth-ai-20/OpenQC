# OpenQC Results File Schema (`<job>.results.json`, `schema_version = 1`)

Every completed `openqc run` writes `<job>.results.json` next to the `.log` file as plain JSON with explicit units in field names.

## Top-Level Fields

| Field | Type | Description |
|---|---|---|
| `schema_version` | integer | Always `1`. |
| `job` | object | `name`, `status`, `engine_version`, `backend`, `summary`. |
| `energy` | object | `total_energy_ha` (`Eh`). |
| `payload` | object | Full method/job payload (`scf`, `opt_steps`, `frequencies`, `raman`, `scan`, `irc`, `nmr`, `esp_charges`, `thermochemistry`, etc.). |
| `telemetry` | object or null | Structured `telemetry.json` block (`schema_version: 1`) with `JOB`, `TIME`, `CPU`, `MEMORY`, `DISK`, `GPU`, `ENERGY`, and `COST BASIS`. |
