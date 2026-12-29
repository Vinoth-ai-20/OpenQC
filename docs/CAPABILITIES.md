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

- **HF GIAO NMR:** `18/18` completed rows match PySCF `2.15.1` + `pyscf-properties 0.1.0` to `<= 6.385e-6 ppm`; all 28 rows being finalized with cached/parallel CPHF (`docs/NMR_VALIDATION.md`).
- **DFT GIAO NMR (closed-shell RKS):** `SVWN5`, `PBE`, `BLYP`, `B3LYP`, and `PBE0` implemented (`v0.2.48`); remains `experimental` pending external PySCF `pyscf.prop.nmr.RKS` validation rows.
- **Unsupported NMR:** meta-GGAs (`TPSS`, `M06-2X`), range-separated hybrids (`wB97X-D`), open-shell (`UHF`, `ROHF`, `UKS`), and `SCRF + NMR` return `UnsupportedFeature`.
