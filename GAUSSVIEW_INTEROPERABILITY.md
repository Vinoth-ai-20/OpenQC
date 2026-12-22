# External Visualizer Interoperability Specification

**Role of External Visualizers:** Optional interoperability targets (never modified, never patched, never impersonated). Primary open-source frontend is **OpenQB**.

---

## 1. Technically Achievable File Interoperability Matrix (Question I)

| Format | Direction | Achievable Fidelity | Technical Notes & Verification Gate |
|---|---|---|---|
| **`.gjf` / `.com`** (Input Decks) | Import (`OpenQC` reads) & Export (if requested) | **High** (for supported keywords) | Standard Link 0, Route (`#`), Title, Charge/Mult, Cartesian/Z-matrix, `Gen`/`GenECP`, `ModRedundant`. Unsupported keywords fail explicitly with clear diagnostics. |
| **`.fchk` / `.fch`** (Formatted Checkpoint) | Export (`OpenQC` writes) | **High** (for core blocks) | Publicly documented ASCII typed-block format (`I`/`R`/`C` headers, `5I12`/`5E16.8` formatting). Care required with **Cartesian vs. Spherical shell types** (`0=s, 1=p, -1=sp, 2=6d, -2=5d, 3=10f, -3=7f`), contraction normalization (`P(S=P)` vs. standard shells), and MO coefficient ordering! |
| **`.cub` / `.cube`** (Volumetric Grid) | Export (`OpenQC` writes) | **High** | Standard Bohr-unit ASCII grid (`NATOMS > 0` for density/ESP; `NATOMS < 0` + trailing MO index row for orbitals). Directly readable by both `Molecular-Workbench` and GaussView. |
| **`.log` / `.out`** (Text Output) | Export (`OpenQC` writes) | **Partial / Caution** | `OpenQC` prints its **own** honest banner (`OpenQC`), never Gaussian headers. **Do not claim GaussView `.log` parser compatibility** unless explicitly tested against a licensed GaussView installation, because GaussView's `.log` reader looks for specific Gaussian-internal formatting patterns (e.g., `Standard orientation:`, `Entering Gaussian System`). Prefer `.fchk` + `.cub` for clean visualization exchange! |
| **`.chk` / `.rwf`** (Binary Checkpoint / Scratch) | **Not Supported** | **Zero (Out of Scope)** | Proprietary Fortran unformatted/binary layouts. We never reverse-engineer `.chk` or impersonate `g16.exe` / `formchk`. |

---

## 2. Critical `.fchk` Ordering & Normalization Trap

A well-known pitfall when writing `.fchk` files for external visualizers (including OpenQB):

1. **Basis Function Ordering:** Gaussian orders Cartesian $d$-functions as `XX, YY, ZZ, XY, XZ, YZ` (and $p$ as `X, Y, Z`; spherical $5d$ as $d_0, d_{+1}, d_{-1}, d_{+2}, d_{-2}$). If `libcint` or our internal integral engine uses a different order (e.g., `XY, XZ, YZ, XX, YY, ZZ` or Condon-Shortley phase differences), the MO coefficient columns **must** be permuted into documented Gaussian `.fchk` order upon export, otherwise orbital lobes render rotated/corrupted!
2. **Primitive Normalization:** Gaussian's `.fchk` `Contraction coefficients` assume specific primitive radial/angular normalizations. Every exported `.fchk` must be tested in Phase 3/7 by computing orbital density $\sum_i |\psi_i(\mathbf{r})|^2$ from the `.fchk` and verifying $\int \rho(\mathbf{r})\,d\mathbf{r} = N_e$!

---

## 3. External Testing Boundary

- Compatibility is documented and verified directly against **OpenQB** and standard open-source `.gjf`/`.fchk`/`.cub` format specifications.
