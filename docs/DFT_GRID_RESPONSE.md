# DFT Grid-Response Convention

This document records how OpenQC and PySCF treat nuclear derivatives of Becke-partitioning grid weights in analytical DFT nuclear gradients.

## Current Convention

- **OpenQC (`crates/dft-core`, `crates/gradients`):** Analytical DFT gradients evaluate the Pulay basis-function derivatives of the density $\nabla_A \rho$ and $\nabla_A \gamma$ on a fixed Becke–Treutler–Lebedev grid (`(99,590)` UltraFine by default), **without** the nuclear derivative of the Becke quadrature weights $\partial w_g / \partial \mathbf{R}_A$.
- **PySCF (`pyscf.grad.rks.Gradients.grid_response`):** Defaults to `grid_response = False` (same fixed-grid convention as OpenQC). When explicitly set to `True`, PySCF includes the weight-derivative term $\sum_g (\partial w_g / \partial \mathbf{R}_A) \varepsilon_{\text{xc}}(\mathbf{r}_g) \rho(\mathbf{r}_g)$.

## Measured Magnitude of the Effect

From the committed `validation/reference/` JSONs (B3LYP/6-31G(d), UltraFine `(99,590)` grid):

| Molecule | `grid_response = False` (`Eh/bohr`) | `grid_response = True` (`Eh/bohr`) | Difference (`Eh/bohr`) |
| :--- | :---: | :---: | :---: |
| $\text{H}_2\text{O}$ (`h2o_b3lyp_631gd_grad` vs `dft_gradient_ha_bohr`) | `0.01395938` | `0.01395857` | `8.11e-7` |
| $\text{C}_6\text{H}_6$ (`benzene_b3lyp_d3bj_grad` validation diff) | — | — | `2.51e-6` |

## Validation Matrix Alignment

- `h2o_b3lyp_d3bj_grad` and `benzene_b3lyp_d3bj_grad` were previously marked `grid_response = "matched"`, causing `generate_references.py` to set `g_mod.grid_response = True` while all other DFT gradient rows used `False`.
- As of `v0.2.42`, `generate_references.py` sets `g_mod.grid_response = (row["grid_response"] == "matched")`, and both D3 gradient rows use `grid_response = "none"` to match OpenQC and `h2o_b3lyp_631gd_grad`. No tolerance was changed.

## Design Note: Implementing Becke-Weight Derivatives

To achieve exact translational invariance and exact match to `grid_response = True` on arbitrary grids:

1. Compute the analytical derivative of the Becke switching polynomial $s(\mu_{ij})$ and atom weight $w_g = P_A(\mathbf{r}_g) / \sum_B P_B(\mathbf{r}_g)$ with respect to nuclear coordinates $\mathbf{R}_C$ (for grid point $\mathbf{r}_g$ belonging to parent atom $A$, moving $\mathbf{R}_A$ shifts $\mathbf{r}_g$ rigidly as well as changing $\mu_{AB}$).
2. Contract $\partial w_g / \partial \mathbf{R}_C$ with the local energy density $f_g = \rho_g \varepsilon_{\text{xc},g}$ (and accumulate the parent-atom shift term into $\mathbf{g}_A$ via translational sum rule).
3. Verify against central finite differences of the total DFT energy ($\Delta < 10^{-8}\,E_h/a_0$) on both coarse `(50,194)` and UltraFine `(99,590)` grids.
