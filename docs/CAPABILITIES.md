# OpenQC Capabilities Schema

OpenQC exposes machine-readable engine capabilities through two identical CLI entry points:

- `openqc capabilities --json`
- `openqc --capabilities`

Both commands emit the exact same JSON object to stdout for host UIs and orchestrators (for example, OpenQB).

## Key Fields

| Field | Description |
| :--- | :--- |
| `engine` | Always `"OpenQC"` |
| `version` | Workspace version (`X.Y.Z`) |
| `protocol_version` | RPC / schema protocol version (`"1.0"`) |
| `schema_versions` | `{ capabilities_schema, results_schema, protocol_version }` |
| `methods` | Supported electronic-structure methods |
| `functionals` | Array of `{ name, source, family, hf_exchange_fraction }` |
| `basis_sets` | Array of `{ name, element_range }` generated from `basis_sets::supported_builtin_bases()` |
| `features` | Array of `{ name, status, guard_reason }` (`validated`, `experimental`, `unsupported`), synced with `input_parser::EXPERIMENTAL_METHODS` |
| `optional_libraries` | Live runtime probe status for `s-dftd3`, plus planned `libxc` and `s-dftd4` entries |
| `nmr_status` | Machine-readable NMR GIAO status (`hf_giao`, `dft_giao_lda_gga_hybrid`, supported/unsupported functionals, `open_shell_nmr`) |
| `backend` | Active default compute backend capability summary |
| `available_backends` | All detected compute backends (CPU, optional CUDA) |

## NMR Status

- **HF GIAO NMR:** `26/28` rows validated against PySCF `2.15.1` + `pyscf-properties 0.1.0` (`9.23e-8`–`6.39e-6 ppm`, `tol=0.05 ppm`); remains in `EXPERIMENTAL_METHODS` until `benzene/def2-TZVP` and `benzene/cc-pVTZ` complete (`docs/NMR_VALIDATION.md`).
- **DFT GIAO NMR (closed-shell RKS):** `32/34` rows validated against PySCF `2.15.1` (`1.44e-7`–`1.19e-5 ppm` isotropic, `2.41e-7`–`1.79e-5 ppm` eigenvalues; `SVWN5` `2/2`, `BLYP` `2/2`, `PBE0` `2/2`, `B3LYP` `13/14`, `PBE` `13/14`). `B3LYP` and `PBE` remain pending optimization on `benzene/def2-TZVP` (`>180 s`).
- **Unsupported NMR:** meta-GGAs (`TPSS`, `M06-2X`), range-separated hybrids (`wB97X-D`), open-shell (`UHF`, `ROHF`, `UKS`), and `SCRF + NMR` return `UnsupportedFeature`.
