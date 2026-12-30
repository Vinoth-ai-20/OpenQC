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
| `optional_libraries` | Live runtime probe status for `s-dftd3`, `s-dftd4` (`dftd4`), and `libxc` (aliases + functional count) |
| `nmr_status` | Machine-readable NMR GIAO status (`hf_giao`, `dft_giao_lda_gga_hybrid`, supported/unsupported functionals, `open_shell_nmr`) |
| `symmetry` (in `results.json`) | Additive schema-1 field reporting detected `point_group`, `mode`, `tolerance_ang`, `is_linear`, `has_inversion`, `principal_axis_order`, `symmetry_number`, `reoriented`, `symmetrized`, `standard_axes`, `center_of_mass_bohr`, and `principal_irrep` |
| `backend` | Active default compute backend capability summary |
| `available_backends` | All detected compute backends (CPU, optional CUDA) |

## NMR Status

- **HF GIAO NMR:** `28/28` rows validated against PySCF `2.15.1` + `pyscf-properties 0.1.0` (`tol=0.05 ppm` iso, `0.1 ppm` eigenvalues); promoted out of `EXPERIMENTAL_METHODS` (`docs/NMR_VALIDATION.md`).
- **DFT GIAO NMR (closed-shell RKS):** `34/34` rows validated against PySCF `2.15.1` (`SVWN5` `2/2`, `BLYP` `2/2`, `PBE0` `2/2`, `B3LYP` `14/14`, `PBE` `14/14`).
- **Unsupported NMR:** meta-GGAs (`TPSS`, `M06-2X`), range-separated hybrids (`wB97X-D`), runtime `libxc` functionals, open-shell (`UHF`, `ROHF`, `UKS`), and `SCRF + NMR` return `UnsupportedFeature`.
