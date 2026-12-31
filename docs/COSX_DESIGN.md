# Semi-Numerical Exchange (COSX / sgx) Design

This document specifies a future pure-Rust **Chain-of-Spheres Exchange (COSX)** /
semi-numerical exact exchange (`sgx`) implementation for hybrid DFT and
Hartree-Fock calculations on medium-to-large molecules (`N_basis = 500–3,000+`).

> **Status:** Design only (not yet implemented). Target: post-`v0.3.x`.

## Motivation

On `glycine_dense_12` (`120` atoms, `1,020` basis functions, B3LYP/6-31G(d),
6 CPU threads), full analytical four-center direct J/K dominates wall time:

- `Direct J/K` Cycle 2 (`ΔP`): `244.61 s` (`322.88M` shell quartets)
- `XC evaluation`: `17.87 s`
- `Diagonalization`: `0.12 s`

For `DNA-AGTC_2.gjf` (`137` atoms, `1,382` basis functions, B3LYP/6-31G(d)),
the exact 8-fold ERI cache requires `309.5 GB`, forcing direct SCF.
Semi-numerical exchange replaces the $O(N^4)$ four-center exchange contraction
with an $O(N_{\text{grid}} N^2) \to O(N^2)$ (linear-scaling with screening)
mixed numerical/analytical procedure using OpenQC's existing DFT grid
infrastructure.

## Algorithm

For a closed-shell density $P_{\mu\nu} = 2 \sum_i C_{\mu i} C_{\nu i}$
(or per-spin $P^\sigma_{\mu\nu}$ for UKS/UHF), the exact exchange matrix is:

$$K_{\mu\nu} = \sum_{\lambda\sigma} (\mu\lambda|\nu\sigma) P_{\lambda\sigma}
  \approx \sum_g w_g \, \phi_\mu(\mathbf{r}_g) \, \sum_\lambda A_{\lambda}(\mathbf{r}_g) \, F_{\nu\lambda}(\mathbf{r}_g)$$

In **Chain-of-Spheres / Pseudospectral** form (Neese et al. 2009; Izsak & Neese 2011):

1. **Grid batch evaluation (reusing `PrecomputedGridAo`):** For each spatial
   batch of points $\{(\mathbf{r}_g, w_g)\}$ with active AO list
   $\mathcal{A}_B$ ($m_B = |\mathcal{A}_B| \ll N$ for large molecules):
   - Evaluate weighted AO values $\tilde{\phi}_\mu(\mathbf{r}_g) = \sqrt{w_g}\,\phi_\mu(\mathbf{r}_g)$.
   - Compute the occupied-orbital or density half-transform:
     $$F_{\lambda g} = \sum_{\sigma \in \mathcal{A}_B} P_{\lambda\sigma} \phi_\sigma(\mathbf{r}_g)$$
     (or, using MO coefficients directly, $F_{i g} = \sum_{\sigma \in \mathcal{A}_B} C_{\sigma i} \phi_\sigma(\mathbf{r}_g)$, which reduces rank from $N$ to $n_{\text{occ}}$!).
2. **One-electron electrostatic potential (3-center analytical integral):**
   For each point $\mathbf{r}_g$ and active shell pair $(\mu, \lambda)$
   (screened by shell-pair bounding boxes / Schwarz-like $1/r$ decay):
   $$A_{\mu\lambda}(\mathbf{r}_g) = \int \frac{\phi_\mu(\mathbf{r}') \phi_\lambda(\mathbf{r}')}{|\mathbf{r}' - \mathbf{r}_g|} \, d\mathbf{r}'$$
   Note that `molecular_integrals::one_electron` already computes nuclear
   attraction integrals $\langle \mu | 1/|\mathbf{r}-\mathbf{R}| | \nu \rangle$
   for arbitrary point positions $\mathbf{R}$, and can be batched over grid
   points with shared Hermite $E_t^{i,j}$ pair data!
3. **Contract back to AO space:**
   $$G_{\mu g} = \sum_{\lambda} A_{\mu\lambda}(\mathbf{r}_g) F_{\lambda g}, \qquad
     K^{\text{raw}}_{\mu\nu} = \sum_g \tilde{\phi}_\mu(\mathbf{r}_g) \, \tilde{G}_{\nu g}$$
   Symmetrize $K = \frac{1}{2}(K^{\text{raw}} + (K^{\text{raw}})^T)$.
4. **Overlap-Fitting (COSX-SF / `df-sgx`):**
   Numerical quadrature introduces small non-variational errors in $K$ unless
   either a dense grid is used or **overlap fitting** (Izsak & Neese 2011;
   PySCF `sgx` `dfj=True` / `pjs`) is applied:
   $$Q_{\mu\nu} = \sum_g w_g \phi_\mu(\mathbf{r}_g) \phi_\nu(\mathbf{r}_g), \qquad
     K^{\text{fit}} = S Q^{-1} K^{\text{raw}}$$
   Symmetrize after fitting; for well-conditioned grids $Q$ is solved via
   Cholesky/LDLT of size $N \times N$ once per geometry (`~0.04–0.25 s` at
   `N = 680–1,382`). Alternatively, fit only the residual difference
   $\Delta K = K^{\text{exact}} - K^{\text{COSX}}$ on the final SCF cycle
   ("final-cycle exact K correction") or use `S Q^{-1}` only on the
   non-fitted coarse grid.

## Error Control and Grids

| Grid Tier | Radial/Angular (C/N/O/P) | Typical `abs(ΔE)` vs exact K (`Eh`) | Use Case |
| :--- | :--- | :--- | :--- |
| Coarse (`GridX1`) | `(30, 50)` pruned | `1e-4` – `1e-3` | Early SCF cycles (`abs(ΔP) > 1e-3`) |
| Medium (`GridX2`) | `(50, 110)` pruned | `1e-5` – `1e-4` | Mid-SCF cycles & screening |
| Tight (`GridX3`) | `(75, 194)`–`(75, 302)` | `1e-7` – `1e-6` | Converged SP & Opt |
| Exact-K polish | Analytical screened K | `0` (exact) | Optional final cycle for `< 1e-9 Eh` parity |

- **Screening thresholds:**
  - AO value on grid batch: `1e-10` (coarse) / `1e-12` (tight).
  - Shell-pair electrostatic integral $A_{\mu\lambda}(\mathbf{r}_g)$: skip pair
    $(i, j)$ when $q_{ij}^{\text{1e}} \cdot \max_{\sigma \in \mathcal{A}_B} |P_{\lambda\sigma}| / \max(r_{\min}, 0.5) < \tau_{\text{sgx}}$.
  - Pair-to-point distance culling using existing 3D `ShellSpatialIndex`.
- **Symmetrization & incremental updates:**
  - Incremental `ΔP` exchange works naturally in COSX with a tighter grid
    switch once `RMS(ΔP) < 1e-4`, matching OpenQC's existing grid-ramp logic.
- **Coulomb pairing:**
  - Pair COSX (`K`) with either **RI-J** (`DfIntegrals::compute_j`, already
    validated in OpenQC!) or screened direct `J` (far cheaper than `K` because
    it contracts a single pair-density vector).

## Memory and Compute Estimates

At `N_basis = 1,382` (`DNA-AGTC_2.gjf`, `137` atoms, `n_occ = 330`),
coarse-to-tight COSX grid `(50, 110)` → `~650k` points (`1,700` batches):

- **Peak RAM:**
  - `S`, `Q`, `Q^{-1}`, `P`, `K`, `F`: `< 150 MB` total (`8 * 1382^2 = 15 MB` per matrix).
  - Per-thread batch buffers (`m_B <= 260`, batch size `384`): `< 2 MB/thread`.
  - No ERI cache required (`0 GB` vs `309.5 GB` full 8-fold cache!).
- **Compute vs direct 4-center K (6 CPU threads):**
  - 3-center $A_{\mu\lambda}(\mathbf{r}_g)$ over `~650k` points with `~1,000`
    active shell pairs per batch: estimated **`8–25 s/cycle`** (vs **`100–250 s+`**
    for dense 4-center direct `K`).
  - `J` via **RI-J** (`def2-universal-JKFIT`, `n_aux ~ 4,500`): **`~2–5 s/cycle`**
    and `~1.5–4 GB` RAM (if 3-center integrals are cached in-core) or streamed
    direct.
  - Expected **5×–15× speedup** on `1,000–1,500` function hybrid DFT jobs.

## Gradients

Analytical COSX nuclear gradients (Neese et al. 2009) require:

1. $\partial \phi_\mu(\mathbf{r}_g) / \partial \mathbf{R}_A$ (already available
   in `dft-core` for GGA XC gradients).
2. $\partial A_{\mu\lambda}(\mathbf{r}_g) / \partial \mathbf{R}_A$ (nuclear
   attraction derivative integrals w.r.t. bra/ket centers and grid point).
3. Grid-weight response terms $\partial w_g / \partial \mathbf{R}_A$ (shared
   with [DFT_GRID_RESPONSE.md](DFT_GRID_RESPONSE.md); required for tight
   force agreement `< 1e-6 Eh/bohr`).

Implementation order: energy-only COSX first (SP validation), then analytical
gradients ignoring grid-weight derivatives (documenting residual), then
unified grid-weight response with XC gradients.

## Validation Plan (PySCF `sgx`)

References will be generated solely with open-source **PySCF** (`pyscf.sgx.sgx_fit`):

- `H2O`, `benzene`, `glycine`, `glycine_dense_4` with `B3LYP/6-31G(d)` and
  `PBE0/def2-TZVP`, `dfj=True` (RI-J + sgx) and `dfj=False`.
- Compare:
  1. Energy vs PySCF `sgx` on matched unpruned grid (`1e-7 Eh` target).
  2. Energy convergence ladder `(30, 50) -> (50, 110) -> (75, 194) -> (99, 590)`
     against exact 4-center OpenQC `K`.
  3. Overlap-fitting residual `||S Q^{-1} K^{raw} - K^{exact}||_F`.
  4. `CH3` open-shell `UKS`/`UHF` spin-resolved `K^α`, `K^β`.
  5. Finite-difference gradient check once gradients are added.

## Effort Estimate

| Stage | Scope | Estimate |
| :--- | :--- | :--- |
| Stage 1 | Batched point-potential integrals $A_{\mu\lambda}(\mathbf{r}_g)$ + `ShellSpatialIndex` culling | 1.5 weeks |
| Stage 2 | Closed-shell COSX + `S Q^{-1}` overlap fitting + `RI-J` pairing + `Int=COSX` route keyword | 1.5 weeks |
| Stage 3 | Open-shell UKS/UHF + incremental `ΔP` + coarse-to-tight `GridX` schedule | 1 week |
| Stage 4 | PySCF `sgx` reference exporter + validation matrix rows | 0.5 week |
| Stage 5 | Analytical COSX nuclear gradients | 2 weeks |
| **Total** | | **6.5 weeks** (4.5 weeks energy-only) |

## References

- Neese, F., Wennmohs, F., Hansen, A., & Becker, U. (2009). Efficient,
  approximate and parallel Hartree-Fock and hybrid DFT calculations. A
  "chain-of-spheres" algorithm for the Hartree-Fock exchange. *Chem. Phys.*,
  356, 98–109.
- Izsak, R., & Neese, F. (2011). An overlap fitted chain of spheres exchange
  method. *J. Chem. Phys.*, 135, 144105.
- Sun, Q. et al. (2020). Recent developments in the PySCF program package
  (`pyscf.sgx`). *J. Chem. Phys.*, 153, 024109.
