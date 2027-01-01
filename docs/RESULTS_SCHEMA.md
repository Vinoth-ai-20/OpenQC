# OpenQC Results Schema (`results.json`)

Starting with OpenQC `0.3.0`, `results.json` defaults to **schema version `2`**,
which preserves the OpenQC envelope and embeds a valid QCSchema v1
`AtomicResult` under `qcschema_output`.

Schema version `1` remains fully supported through the `0.3.x` series via
`--results-schema 1` or `OPENQC_RESULTS_SCHEMA=1`.

## Selecting a Schema Version

Precedence:

1. CLI flag: `openqc run input.gjf --results-schema 1` (or `2`)
2. Environment variable: `OPENQC_RESULTS_SCHEMA=1` (or `2`)
3. Default (`0.3.0+`): `2`

## Schema 2 Layout (Default from `0.3.0`)

```json
{
  "schema_version": 2,
  "job": {
    "summary": "Normal termination of OpenQC: E(B3LYP), 8 cycles (-76.4089 Eh)",
    "n_cycles": 8,
    "engine_version": "0.3.2"
  },
  "energy": {
    "total_energy_ha": -76.4089
  },
  "symmetry": {
    "point_group": "C2v"
  },
  "qcschema_output": {
    "schema_name": "qcschema_output",
    "schema_version": 1,
    "molecule": {
      "symbols": ["O", "H", "H"],
      "geometry": [0.0, 0.0, 0.2216, 0.0, 1.4309, -0.8866, 0.0, -1.4309, -0.8866],
      "molecular_charge": 0.0,
      "molecular_multiplicity": 1
    },
    "driver": "energy",
    "model": { "method": "B3LYP", "basis": "6-31G(d)" },
    "keywords": {},
    "provenance": { "creator": "OpenQC", "version": "0.3.2", "routine": "openqc.run" },
    "return_result": -76.4089,
    "properties": {
      "return_energy": -76.4089,
      "calcinfo_natom": 3,
      "calcinfo_nbasis": 19,
      "calcinfo_nalpha": 5,
      "calcinfo_nbeta": 5,
      "scf_iterations": 8,
      "scf_total_energy": -76.4089
    },
    "success": true
  },
  "payload": { "...": "full OpenQC payload (orbitals, density, NMR, dispersion, symmetry)" }
}
```

## Schema 1 Layout (Legacy, Opt-in)

```json
{
  "schema_version": 1,
  "job": {
    "summary": "...",
    "n_cycles": 8,
    "engine_version": "0.3.2"
  },
  "energy": {
    "total_energy_ha": -76.4089
  },
  "payload": { "...": "full OpenQC payload" }
}
```

## QCSchema Round Trip (`openqc run --qcschema`)

```bash
openqc run --qcschema input.json output.json
```

Reads a QCSchema v1 `AtomicInput` (`driver`: `energy`, `gradient`, `hessian`,
`properties`), executes OpenQC, and writes a valid QCSchema v1 `AtomicResult`
(encoding unsupported drivers or keywords with `success: false` and `error`).

## Migration from Schema 1 to Schema 2

- Consumers reading `doc["energy"]["total_energy_ha"]` or `doc["payload"]`
  continue to work unchanged.
- Consumers validating `doc["schema_version"] == 1` should either pass
  `--results-schema 1` / `OPENQC_RESULTS_SCHEMA=1` or switch to reading
  `doc["qcschema_output"]`.
