# Density-Fitting (`RI-J` / `RI-JK`) Nuclear Gradient Design

This document specifies the equations, memory/compute cost, angular-momentum requirements, and staged implementation plan for analytical nuclear gradients of density-fitted closed-shell `RI-J` (pure DFT) and `RI-JK` (RHF and global hybrid DFT) single-point energies in OpenQC.

## 1. Energy Expression

Given orbital basis $\{\phi_\mu\}$ and auxiliary fitting basis $\{\chi_P\}$ with Coulomb metric $J_{PQ} = (P|Q)$ and three-center integrals $I_{\mu\nu,P} = (\mu\nu|P)$:

- Fitting coefficients for the Coulomb density:
  $$\gamma_P = \sum_Q (J^{-1})_{PQ} \sum_{\lambda\sigma} D_{\lambda\sigma} (\lambda\sigma|Q)$$
- For `RI-J`:
  $$E_J^{\text{RI}} = \frac{1}{2} \sum_{PQ} \tilde{\rho}_P (J^{-1})_{PQ} \tilde{\rho}_Q = \sum_P \tilde{\rho}_P \gamma_P - \frac{1}{2} \sum_{PQ} \gamma_P J_{PQ} \gamma_Q, \qquad \tilde{\rho}_P = \sum_{\mu\nu} D_{\mu\nu} (\mu\nu|P)$$
- For `RI-K` (closed-shell total density $D = 2 C_{\text{occ}} C_{\text{occ}}^T$, $D_{\mu\nu} = 2\sum_i C_{\mu i} C_{\nu i}$):
  $$W^P_{ij} = \sum_{\mu\nu} C_{\mu i} C_{\nu j} (\mu\nu|P), \qquad \Gamma^P_{ij} = \sum_Q (J^{-1})_{PQ} W^Q_{ij}$$
  $$E_K^{\text{RI}} = -c_x \sum_{ij} \sum_{PQ} W^P_{ij} (J^{-1})_{PQ} W^Q_{ij} = -2 c_x \sum_{ij,P} W^P_{ij} \Gamma^P_{ij} + c_x \sum_{ij,PQ} \Gamma^P_{ij} J_{PQ} \Gamma^Q_{ij}$$
  (with $c_x = 1$ for RHF and $c_x = f_{\text{HF}}$ for global hybrid DFT).

## 2. Analytical Nuclear Derivative Formulas

Because the variational SCF condition holds for the fitted energy (the fitting coefficients $\gamma_P$ and $\Gamma^P_{ij}$ satisfy the stationarity equations $\partial E / \partial \gamma_P = 0$ and $\partial E / \partial \Gamma^P_{ij} = 0$), **no CPHF or $Z$-vector response is needed** for the DF energy gradient (only the usual energy-weighted density matrix $W_{\mu\nu} = -\sum_i \varepsilon_i D_{\mu\nu}^{(i)}$ against $S^x_{\mu\nu}$):

$$\frac{\partial E_J^{\text{RI}}}{\partial R_A} = \sum_{\mu\nu,P} D_{\mu\nu} \gamma_P (\mu\nu|P)^x - \frac{1}{2} \sum_{PQ} \gamma_P \gamma_Q (P|Q)^x$$

$$\frac{\partial E_K^{\text{RI}}}{\partial R_A} = -c_x \sum_{\mu\nu,P} \tilde{\Gamma}_{\mu\nu}^P (\mu\nu|P)^x + \frac{c_x}{2} \sum_{PQ} \Lambda_{PQ} (P|Q)^x$$

where the relaxed fitting intermediates are:

- $\tilde{\Gamma}_{\mu\nu}^P = 2 \sum_{ij} C_{\mu i} C_{\nu j} \Gamma^P_{ij}$ (AO-basis three-center back-transformed exchange fitting density, symmetrized in $\mu, \nu$),
- $\Lambda_{PQ} = 2 \sum_{ij} \Gamma^P_{ij} \Gamma^Q_{ij}$ (two-center auxiliary exchange density matrix, symmetric in $P, Q$).

Translational invariance follows directly from:

$$\sum_A (\mu\nu|P)^{R_A} = 0, \qquad \sum_A (P|Q)^{R_A} = 0.$$

The one-electron, Pulay ($S^x$), nuclear-repulsion, and DFT XC gradient terms remain identical to conventional SCF/DFT gradients (`crates/gradients` and `crates/dft-core/src/grad.rs`). Note that DFT grid-response derivatives remain separate and are tracked in [DFT_GRID_RESPONSE.md](DFT_GRID_RESPONSE.md).

## 3. Required Derivative Integrals by Angular Momentum

For arbitrary orbital angular momentum $l_a, l_b$ and auxiliary angular momentum $l_P, l_Q$ (`def2-universal-JKFIT` reaches $l = 4$ (`g`) for `C`–`Ar`, $l = 5$ (`h`) for `Br`–`Kr`, and $l = 6$ (`i`) for `Sc`–`Zn`):

| Integral | Centers | Derivative Strategy | Max Hermite Order (`l_tot + 1`) |
| :--- | :---: | :--- | :---: |
| $(P\|Q)^x$ | 2 | Differentiate $P$ only; apply $-(P\|Q)^{R_P}$ to $Q$ via translational invariance | $l_P + l_Q + 1 \le 13$ |
| $(\mu\nu\|P)^x$ | 3 | Differentiate $\mu$ and $\nu$; obtain $P$ derivative by $-(\mu^x\nu\|P) - (\mu\nu^x\|P)$ (saves one full recurrence!) | $l_a + l_b + l_P + 1 \le 13$ |

Using McMurchie-Davidson recurrences, Cartesian derivatives with respect to a center shift only raise the bra/ket angular momentum by $+1$ (identical to `gradients.rs` for 4-center ERIs):

$$\frac{\partial}{\partial A_x} \chi_a(\mathbf{r}) = 2\alpha_a \chi_{a + \mathbf{1}_x}(\mathbf{r}) - l_{ax} \chi_{a - \mathbf{1}_x}(\mathbf{r}).$$

Since `boys_array` already falls back to exact downward series for $m_{\max} + 6 \ge 21$ and `cartesian_to_spherical_matrix` supports $L \le 20$, **no new Boys or spherical transform infrastructure is required**.

## 4. Memory and Compute Cost

| Term | Memory | Compute Scaling | Notes |
| :--- | :--- | :--- | :--- |
| `RI-J` $\gamma_P$ | $O(N_{\text{aux}})$ | $O(N_{\text{aux}} N^2)$ | Uses already-built `DfIntegrals` (or streamed 3c batches) |
| `RI-J` $(P\|Q)^x$ | $O(3 N_{\text{atoms}})$ accum | $O(N_{\text{aux}}^2)$ | Negligible vs 3c |
| `RI-J` $(\mu\nu\|P)^x$ | $O(N_{\text{aux}} N_{\text{occ}})$ scratch | $O(N_{\text{sh}}^2 N_{\text{aux}})$ | No $O(N^4)$ storage; Schwarz-screened over $(\mu\nu)$ pairs |
| `RI-K` $\Gamma^P_{ij}$ | $O(N_{\text{aux}} N_{\text{occ}}^2)$ | $O(N_{\text{aux}} N N_{\text{occ}}^2)$ | Memory-budgeted in chunks of `i` if $N_{\text{aux}} N_{\text{occ}}^2 \times 8$ exceeds budget |
| `RI-K` $\tilde{\Gamma}^P_{\mu\nu}$ | Chunked over `P` ($O(B_P N^2)$) | $O(N_{\text{aux}} N^2 N_{\text{occ}})$ | Contract directly into $(\mu\nu\|P)^x$ per batch of `P` to avoid storing $N_{\text{aux}} N^2$ |
| `RI-K` $\Lambda_{PQ}$ | $O(N_{\text{aux}}^2)$ | $O(N_{\text{aux}}^2 N_{\text{occ}}^2)$ | Single `faer` `DGEMM` |

## 5. Verification & Test Plan

1. **Derivative-integral unit tests:** Compare $(\mu\nu|P)^x$ and $(P|Q)^x$ against central finite differences ($\Delta R = 10^{-5}$ Bohr) on `H2O/def2-SVP` and `H2O/def2-TZVP` with `def2-universal-JKFIT` (covering `s`–`g` shells); require max error $< 10^{-8}$.
2. **Translational invariance:** Verify $\left\|\sum_A \mathbf{g}_A\right\|_\infty < 10^{-10}$ Eh/bohr on `H2O`, `NH3`, `CH4`, and `C6H6`.
3. **Energy-gradient consistency:** Compare analytic `RI-J` (`PBE`, `BLYP`) and `RI-JK` (`RHF`, `B3LYP`, `PBE0`) gradients against central finite differences of the corresponding DF total energies ($\Delta R = 5 \times 10^{-4}$ Bohr); require max component error $< 10^{-6}$ Eh/bohr.
4. **Comparison with conventional gradients:** Measure `|g_DF - g_conv|` on `H2O` and `benzene` with `def2-SVP`/`def2-TZVP` (expected $\sim 10^{-5}$–$10^{-4}$ Eh/bohr, matching the DF energy error).
5. **External validation rows (`pending_ref`):** Add PySCF `density_fit` nuclear gradient rows (with `grid_response = False` for DFT, matching [DFT_GRID_RESPONSE.md](DFT_GRID_RESPONSE.md)) at `1e-7` Eh/bohr tolerance.

## 6. Staged Implementation Plan

1. **Stage DF-G1:** Implement `compute_df_2c_metric_grad` and `contract_df_3c_grad_j` in `crates/molecular-integrals/src/df_grad.rs` with finite-difference and translational-invariance tests.
2. **Stage DF-G2:** Wire `RI-J` gradients (`PBE`, `BLYP`, `SVWN5`) into `crates/gradients` and `job-runner`; lift the `Force`/`Opt`/`Freq` guard for `RI-J` only.
3. **Stage DF-G3:** Implement batched $\Gamma^P_{ij}$, $\tilde{\Gamma}^P_{\mu\nu}$, and $\Lambda_{PQ}$ for `RI-JK` (`RHF`, `B3LYP`, `PBE0`), respecting the runtime memory budget.
4. **Stage DF-G4:** Add `pending_ref` rows against PySCF `df.grad` and validate via `validation-runner --promote`.
