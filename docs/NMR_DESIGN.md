# NMR Shielding Audit and GIAO Design

This document audits OpenQC's current common-gauge RHF NMR implementation (`crates/scf-core/src/nmr.rs`, `crates/molecular-integrals/src/nmr.rs`, `crates/output-writer/src/log_writer.rs`) and specifies the design, equations, memory/cost estimates, angular-momentum analysis, test plan, PySCF validation plan, and staged roadmap for Gauge-Including Atomic Orbitals (GIAO).

## 1. Current Implementation Audit

| Component | File & Line | Implemented Behavior | Status / Gap |
| :--- | :--- | :--- | :--- |
| Shielding entry point | `crates/scf-core/src/nmr.rs:173` | `compute_nmr_shielding(molecule, basis, rhf)` computes Ramsey diamagnetic + paramagnetic tensors | Closed-shell RHF only; doc comment incorrectly mentions RKS orbitals |
| Gauge origin | `crates/scf-core/src/nmr.rs:46` | Common gauge origin $\mathbf{O}$ at center of nuclear charge | Not gauge-origin independent; `NMR=GIAO` is accepted with a warning note |
| Integral bundle | `crates/molecular-integrals/src/nmr.rs:29` | Exact analytical $\mathbf{L}^{\mathbf{O}}$, PSO $\mathbf{r}_N \times \nabla / r_N^3$, and common-gauge diamagnetic $3\times 3$ matrices | No GIAO phase-factor derivative integrals ($\partial/\partial\mathbf{B}$ of $S, T, V, \text{ERI}$); serial, unscreened |
| Spherical shells | `crates/molecular-integrals/src/nmr.rs:248` | Transforms Cartesian blocks with `cartesian_to_spherical_matrix` for $L \ge 2$ (`d`, `f`, `g`) | Correct for current operators; must be extended to $\partial/\partial\mathbf{B}$ blocks |
| CPHF response | `crates/scf-core/src/nmr.rs:191` | Dense `n_ov x n_ov` LU solve of $A_{\text{mag}} Y^{\mathbf{B}} = \frac{1}{2} L_{ai}$ using full MO ERI tensor | $O(N^5)$ transform + $O(N^4)$ memory + $O(n_{ov}^3)$ solve; not iterative/direct |
| CPHF matrix | `crates/scf-core/src/nmr.rs:208` | $A_{ai,bj}^{\text{mag}} = (\varepsilon_a - \varepsilon_i)\delta_{ab}\delta_{ij} - [(ab\|ij) - (aj\|ib)]$ | Exact for pure RHF (100% HF exchange); not parameterized by hybrid $c_x$ |
| Diamagnetic term | `crates/scf-core/src/nmr.rs:240` | $\sigma_{N,\alpha\beta}^{\text{dia}} = \frac{1}{2}\alpha^2 \cdot 10^6 \,\mathrm{Tr}(P h_{N,\alpha\beta}^{\text{dia}})$ | Matches common-gauge Ramsey formula |
| Paramagnetic term | `crates/scf-core/src/nmr.rs:254` | $\sigma_{N,\alpha\beta}^{\text{para}} = -2 \alpha^2 \cdot 10^6 \sum_{ai} Y_{ai,\beta}^{\mathbf{B}} (\mathrm{PSO}_{N,\alpha})_{ai}$ | Missing GIAO occupied-occupied overlap term and $\partial \mathrm{PSO}/\partial \mathbf{B}$ |
| Functionals | `crates/job-runner/src/lib.rs:1983` | `DFT NMR` blocked with `UnsupportedFeature` | RKS/UKS GIAO not implemented |
| Output block | `crates/output-writer/src/log_writer.rs:718` | Prints `Isotropic`, `Anisotropy`, `(Dia, Para)`, and symmetrized `Eigenvalues` in absolute ppm | No TMS chemical shift referencing; full $3\times 3$ tensor is in JSON only |
| Units & constants | `crates/scf-core/src/nmr.rs:16` | CODATA 2018 $\alpha = 7.297\,352\,569\,3 \times 10^{-3}$; `ppm_scale` $= \alpha^2 \times 10^6$ | Exact atomic-unit-to-ppm conversion |
| Method guard | `crates/input-parser/src/lib.rs:141` | `HF NMR` listed in `EXPERIMENTAL_METHODS` | Prints `EXPERIMENTAL` banner and common-gauge note |
| Existing tests | `crates/scf-core/tests/nmr_nbo_test.rs` | Smoke checks on RHF shielding and static polarizability | No invariant/sum-rule, symmetry, finite-field, or PySCF reference checks |

### Audit Notes on Current Equations

- For a purely imaginary, antisymmetric perturbation $B_\beta$ in a common gauge, the CPHF matrix contains only the exchange combination $-[(ab|ij) - (aj|ib)]$ because the Coulomb term vanishes by antisymmetry of $U_{bj}^{\mathbf{B}}$.
- `compute_nmr_integrals` loops over all shell pairs and all atoms with no `rayon` parallelism or distance screening.
- `crates/scf-core/src/nmr.rs` contains `transform_ao_eri_all_mo`, which allocates full dense $O(N^4)$ tensors (`t1`, `t2`, `t3`, `out`), making large basis sets (`def2-TZVP`, `cc-pVTZ` on benzene) memory-prohibitive.

## 2. HF GIAO Theory and Equations

### References

- Ditchfield, R. (1974). Self-consistent perturbation theory of diamagnetism. I. A gauge-invariant LCAO method for N.M.R. chemical shifts. *Molecular Physics*, 27(4), 789–807.
- Wolinski, K., Hinton, J. F., & Pulay, P. (1990). Efficient implementation of the gauge-independent atomic orbital method for NMR chemical shift calculations. *Journal of the American Chemical Society*, 112(23), 8251–8260.
- Helgaker, T., & Jørgensen, P. (1991). An electronic Hamiltonian for origin independent calculations of magnetic properties. *Journal of Chemical Physics*, 95(4), 2595–2601.
- Helgaker, T., Jaszuński, M., & Ruud, K. (1999). *Ab Initio* methods for the calculation of NMR shielding and indirect spin–spin coupling constants. *Chemical Reviews*, 99(1), 293–352.

### Gauge-Including Atomic Orbitals (London Orbitals)

Each basis function centered at $\mathbf{R}_\mu$ acquires a magnetic-field-dependent phase factor:

$$\chi_\mu(\mathbf{r}; \mathbf{B}) = \exp\!\left[-\frac{i}{2}(\mathbf{B} \times \mathbf{R}_\mu)\cdot\mathbf{r}\right] \phi_\mu(\mathbf{r})$$

where $\mathbf{B}$ is the uniform external magnetic field. The shielding tensor of nucleus $N$ is the mixed second derivative of the electronic energy with respect to the external field $B_\beta$ and the nuclear magnetic moment $m_{N,\alpha}$:

$$\sigma_{N,\alpha\beta} = \left.\frac{\partial^2 E}{\partial m_{N,\alpha}\,\partial B_\beta}\right|_{\mathbf{m}_N = 0,\,\mathbf{B} = 0}$$

### Shielding Contributions

Using the density matrix $P_{\mu\nu} = 2\sum_i^{\text{occ}} C_{\mu i} C_{\nu i}$ and its first-order magnetic-field derivative $P_{\mu\nu}^{B_\beta} = \partial P_{\mu\nu}/\partial B_\beta$ (purely imaginary, antisymmetric in the AO basis for real orbitals), the closed-shell HF GIAO shielding tensor splits into:

$$\sigma_{N,\alpha\beta} = \sum_{\mu\nu} P_{\mu\nu} \left.\frac{\partial^2 h_{\mu\nu}}{\partial m_{N,\alpha}\,\partial B_\beta}\right|_0 + \sum_{\mu\nu} \frac{\partial P_{\mu\nu}}{\partial B_\beta} \left.\frac{\partial h_{\mu\nu}}{\partial m_{N,\alpha}}\right|_0$$

1. **Diamagnetic (DSO) + GIAO-diamagnetic term**:

   $$\frac{\partial^2 h_{\mu\nu}}{\partial m_{N,\alpha}\,\partial B_\beta} = \frac{\alpha^2}{2}\langle \phi_\mu | \frac{(\mathbf{r}-\mathbf{R}_\nu)\cdot(\mathbf{r}-\mathbf{R}_N)\delta_{\alpha\beta} - (r_\alpha - R_{N,\alpha})(r_\beta - R_{\nu,\beta})}{r_N^3} | \phi_\nu \rangle + \frac{i\alpha^2}{2}\left[(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}\right]_\beta \cdots$$

   In the Wolinski–Hinton–Pulay (1990) symmetric form, the first-order GIAO phase factor $(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}$ acts on the PSO operator, giving the origin-independent diamagnetic matrix:

   $$h_{N,\alpha\beta,\mu\nu}^{\text{dia,GIAO}} = \frac{\alpha^2}{2}\langle \phi_\mu | \frac{(\mathbf{r}-\mathbf{R}_\nu)\cdot(\mathbf{r}-\mathbf{R}_N)\delta_{\alpha\beta} - (r_\alpha - R_{N,\alpha})(r_\beta - R_{\nu,\beta})}{r_N^3} | \phi_\nu \rangle + \frac{\alpha^2}{2}\langle \phi_\mu | \left[\frac{1}{2}(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}\right]_\beta \frac{[(\mathbf{r}-\mathbf{R}_N)\times\nabla]_\alpha}{r_N^3} | \phi_\nu \rangle$$

   Because every operator contains only relative vectors $(\mathbf{r}-\mathbf{R}_\nu)$, $(\mathbf{r}-\mathbf{R}_N)$, and $(\mathbf{R}_\mu - \mathbf{R}_\nu)$, the final tensor is strictly invariant to shifting the global gauge origin $\mathbf{O}$.

2. **Paramagnetic (PSO) + GIAO overlap-reorthonormalization term**:

   The perturbed density matrix in the AO basis splits into an occupied–occupied (reorthonormalization) piece from $S^{B_\beta}$ and an occupied–virtual (CPHF response) piece:

   $$P^{B_\beta} = -P S^{B_\beta} P + 2\left(C_{\text{occ}} U_{ov}^{B_\beta,\dagger} C_{\text{virt}}^T - C_{\text{virt}} U_{ov}^{B_\beta} C_{\text{occ}}^T\right)$$

   - The $-P S^{B_\beta} P$ term is **GIAO-specific** (absent in common-gauge calculations) and cancels gauge-dependent contributions in the occupied space.
   - The $U_{ov}^{B_\beta}$ term yields the paramagnetic response contracted with the PSO integrals $h_{N,\alpha,\mu\nu}^{\text{PSO}} = -i\alpha^2 \langle \phi_\mu | [(\mathbf{r}-\mathbf{R}_N)\times\nabla]_\alpha / r_N^3 | \phi_\nu \rangle$.

### Required Derivative Integrals

1. **With respect to external magnetic field $\mathbf{B}$** (all purely imaginary, antisymmetric in AO indices):
   - **Overlap derivative** $S_{\mu\nu}^{B_\beta} = \frac{i}{2}\langle \phi_\mu | [(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}]_\beta | \phi_\nu \rangle$ (reduces to shifted dipole integrals; **zero** for same-center pairs $\mathbf{R}_\mu = \mathbf{R}_\nu$).
   - **Kinetic derivative** $T_{\mu\nu}^{B_\beta}$: combines the GIAO phase derivative $\frac{i}{2}[(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}]_\beta (-\frac{1}{2}\nabla^2)$ with the orbital angular momentum relative to $\mathbf{R}_\nu$, $\frac{i}{2}[(\mathbf{r}-\mathbf{R}_\nu)\times(-i\nabla)]_\beta$.
   - **Nuclear attraction derivative** $V_{\mu\nu}^{B_\beta} = -\sum_A Z_A \frac{i}{2}\langle \phi_\mu | [(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}]_\beta / r_A | \phi_\nu \rangle$ (requires 1st-order dipole-weighted Coulomb integrals).
   - **Two-electron (ERI) derivative** $(\mu\nu|\lambda\sigma)^{B_\beta}$:

     $$(\mu\nu|\lambda\sigma)^{B_\beta} = \frac{i}{2}\langle \phi_\mu\phi_\lambda | \frac{[(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}_1 + (\mathbf{R}_\lambda - \mathbf{R}_\sigma)\times\mathbf{r}_2]_\beta}{r_{12}} | \phi_\nu\phi_\sigma \rangle$$

     This is the dominant compute term in GIAO HF. Only the contracted $G^{B_\beta}[P]$ skeleton matrix (3 antisymmetric $N\times N$ matrices, one per field direction $\beta = x, y, z$) is needed for the CPHF right-hand side—the 4-index derivative ERI tensor is **never** stored.
2. **With respect to nuclear magnetic moment $\mathbf{m}_N$**:
   - **PSO** $h_{N,\alpha}^{\text{PSO}} = \langle \phi_\mu | [(\mathbf{r}-\mathbf{R}_N)\times\nabla]_\alpha / r_N^3 | \phi_\nu \rangle$ (already implemented in `crates/molecular-integrals/src/nmr.rs`).
   - **DSO + GIAO-DSO** $h_{N,\alpha\beta}^{\text{dia,GIAO}}$ (extends existing `dia_per_atom` by replacing $\mathbf{O}$ with $\mathbf{R}_\nu$ and adding the $\frac{1}{2}(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}$ phase term contracted with the PSO operator).

### Magnetic CPHF Equations

Following Wolinski, Hinton & Pulay (1990), define the skeleton magnetic Fock derivative in the MO basis:

$$\mathcal{F}_{pq}^{B_\beta} = h_{pq}^{B_\beta} + G_{pq}^{B_\beta}[P] - \frac{1}{2}\left(S_{pq}^{B_\beta}\varepsilon_q + \varepsilon_p S_{pq}^{B_\beta}\right) - G_{pq}[P S^{B_\beta} P]$$

(where $G_{pq}^{B_\beta}[P]$ contracts the unperturbed density $P$ with the derivative ERIs $(\mu\nu|\lambda\sigma)^{B_\beta}$, and $G_{pq}[P S^{B_\beta} P]$ contracts the antisymmetric density matrix $-P S^{B_\beta} P$ with the **unperturbed** ERIs).

The imaginary orbital response coefficients $U_{ai}^{B_\beta}$ ($a \in \text{virt}, i \in \text{occ}$) satisfy the linear CPHF equation (for each $\beta \in \{x, y, z\}$):

$$(\varepsilon_a - \varepsilon_i) U_{ai}^{B_\beta} - \sum_{bj} \left[(ab|ij) - (aj|ib)\right] U_{bj}^{B_\beta} = -\mathcal{F}_{ai}^{B_\beta}$$

For Stage 1, replace the current dense $O(n_{ov}^3)$ LU solver with a **preconditioned conjugate-gradient / DIIS-accelerated direct iterative solver** (matrix–vector products evaluated directly from the unperturbed ERI cache or direct AO contraction with an antisymmetric density matrix $\Delta P = C_{\text{virt}} U C_{\text{occ}}^T - C_{\text{occ}} U^T C_{\text{virt}}^T$). This drops memory from $O(N^4)$ to $O(N^2)$ and matches the SCF scaling.

## 3. Angular-Momentum Analysis (`p`, `d`, `f` Shells)

In McMurchie–Davidson / Hermite Gaussian evaluation, the GIAO factor $(\mathbf{R}_\mu - \mathbf{R}_\nu)\times\mathbf{r}$ multiplies the integrand by one Cartesian power of $\mathbf{r}$ (equivalent to raising angular momentum on $\phi_\mu$ or $\phi_\nu$ by $+1$). The derivative operators ($\nabla$, $\nabla^2$, $\mathbf{r}_N/r_N^3$) raise angular momentum as follows:

| Integral | Max Extra $L$ on Bra/Ket | Max Hermite Index ($s, p, d, f$) | Notes |
| :--- | :--- | :--- | :--- |
| $S^{B_\beta}$ | $+1$ | $L_a + L_b + 1 \le 7$ | Exact via shifted overlap (`(a\|r_k\|b)`) |
| $T^{B_\beta}$ | $+1$ (`L`) or $+2$ (`r×∇²`) | $L_a + L_b + 2 \le 8$ | Uses 1D Hermite recurrence up to $l_b + 2$ |
| $V^{B_\beta}$ | $+1$ | $L_a + L_b + 1 \le 7$ | Boys order up to $m_{\max} = L_a + L_b + 1 = 7$ |
| $(\mu\nu\|\lambda\sigma)^{B_\beta}$ | $+1$ on one pair | $L_a + L_b + L_c + L_d + 1 \le 13$ | Boys order up to $13$ for `(ff\|ff)` |
| `PSO` | $+1$ | $L_a + L_b + 2 \le 8$ | Already implemented; Hermite $R$ up to $L+2$ |
| `DSO + GIAO-DSO` | $+2$ (phase $\times$ `r`) | $L_a + L_b + 3 \le 9$ | Phase factor raises ket by $+1$ relative to common-gauge DSO |

For **spherical** basis sets (`def2-SVP`, `def2-TZVP`, `cc-pVTZ`), all derivative blocks must be transformed from Cartesian to spherical harmonics using `cartesian_to_spherical_matrix` **after** applying the $(\mathbf{R}_\mu - \mathbf{R}_\nu)\times$ prefactor (since $\mathbf{R}_\mu$ and $\mathbf{R}_\nu$ depend only on the shell center, not on the Cartesian component).

## 4. Memory and Cost Estimates

Representative sizes ($N$ = AO basis functions, $n_{\text{occ}}$ = doubly occupied orbitals):

| System / Basis | $N$ | $n_{\text{occ}}$ | $n_{ov}$ | Current Dense `MO ERI` | Current Dense $A_{\text{mag}}$ | Direct Iterative GIAO (Stage 1) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\text{H}_2\text{O}$ / `6-31G(d)` | 19 | 5 | 70 | 1.0 MB | 0.04 MB | `< 1 MB` |
| $\text{H}_2\text{O}$ / `cc-pVTZ` | 58 | 5 | 265 | 90 MB | 0.56 MB | `< 2 MB` |
| $\text{CO}$ / `def2-TZVP` | 62 | 7 | 385 | 118 MB | 1.2 MB | `< 2 MB` |
| $\text{C}_6\text{H}_6$ / `6-31G(d)` | 102 | 21 | 1,701 | 866 MB | 23 MB | `~3 MB` |
| $\text{C}_6\text{H}_6$ / `def2-TZVP` | 222 | 21 | 4,221 | **19.4 GB** | **142 MB** | `~12 MB` |
| $\text{C}_6\text{H}_6$ / `cc-pVTZ` | 264 | 21 | 5,103 | **38.8 GB** | **208 MB** | `~18 MB` |

Compute cost of direct GIAO HF (relative to one SCF energy evaluation):

- $G^{B_\beta}[P]$ skeleton build: $\sim 1.5\text{–}3\times$ one direct $J/K$ build (3 field components, computed once; Schwarz-screened by $\max(|\mathbf{R}_\mu - \mathbf{R}_\nu|, |\mathbf{R}_\lambda - \mathbf{R}_\sigma|)$).
- Iterative CPHF (10–15 iterations, 3 RHS vectors): $\sim 3\text{–}5\times$ SCF time using the existing ERI cache/direct contraction (antisymmetric density matrix requires only the exchange-like contraction; Coulomb cancels).
- Total HF GIAO wall time is therefore roughly **$5\text{–}8\times$ a single-point RHF** with $O(N^2)$ memory.

## 5. Self-Contained Test Plan (Invariants & Finite Fields)

1. **Gauge-origin independence**: Evaluate HF GIAO shielding tensors with global origin shifted by $(0,0,0)$, $(10, -25, 50)\,a_0$, and center of nuclear charge. Assert $|\sigma(\mathbf{O}_1) - \sigma(\mathbf{O}_2)| < 10^{-11}\,\text{ppm}$ for all atoms and components.
2. **Translation and rotation invariance**: Translate by an arbitrary vector ($< 10^{-10}\,\text{ppm}$); rotate by an arbitrary $SO(3)$ matrix and verify isotropic shielding $\sigma_{\text{iso}}$ and tensor eigenvalues are invariant ($< 10^{-10}\,\text{ppm}$), while $\sigma' = R \sigma R^T$.
3. **Symmetry equivalences**:
   - $\text{CH}_4$: all 4 H isotropic shieldings agree to $< 10^{-10}\,\text{ppm}$.
   - $\text{NH}_3$: all 3 H agree to $< 10^{-10}\,\text{ppm}$.
   - $\text{H}_2\text{O}$: both H agree to $< 10^{-10}\,\text{ppm}$.
   - $\text{C}_6\text{H}_6$: all 6 C agree and all 6 H agree to $< 10^{-10}\,\text{ppm}$.
4. **Finite-field check of derivative integrals & perturbed density**:
   - Verify $S^{B_\beta}$, $T^{B_\beta}$, $V^{B_\beta}$, and $G^{B_\beta}[P]$ against central finite differences of complex-valued London-orbital integrals with tiny $B_\beta = \pm 10^{-5}\,\text{a.u.}$ ($\Delta < 10^{-8}$).
   - Verify $P^{B_\beta}$ satisfies the idempotency derivative relation $P^{B_\beta} S P + P S^{B_\beta} P + P S P^{B_\beta} = P^{B_\beta}$ to $< 10^{-10}$.
5. **Sum rules / spherical atom limit**:
   - For a closed-shell spherical atom (`He`, `Ne`, `Ar`), the paramagnetic term $\sigma^{\text{para}}$ must vanish identically ($< 10^{-10}\,\text{ppm}$) at the nucleus because $\mathbf{L}_N \psi = 0$, and $\sigma_{\text{iso}} = \sigma_{\text{iso}}^{\text{dia}}$ agrees with the Lamb formula.

## 6. PySCF Validation Plan

- **Workflow dependency**: In PySCF $\ge 2.0$, NMR lives in the separate `pyscf-properties` package (`from pyscf.prop import nmr`). In `.github/workflows/regenerate-validation.yml`, add `pip install pyscf-properties` inside the `qc-refs` conda environment after installing `pyscf` from `conda-forge`.
- **Reference call**: `pyscf.prop.nmr.RHF(mf).kernel()` (returns isotropic + full $3\times 3$ shielding tensors in ppm).
- **Molecule matrix**: `H2O`, `CH4`, `NH3`, `HF`, `CO`, `C2H4`, `benzene` (7 molecules).
- **Basis set matrix**: `6-31G(d)`, `def2-SVP`, `def2-TZVP`, `cc-pVTZ` (28 molecule–basis combinations).
- **Validation tolerance**: **`0.05 ppm`** for isotropic HF GIAO shieldings (and record full $3\times 3$ tensor max difference as diagnostic).

## 7. Staged Implementation Plan

| Stage | Scope | Prerequisite in Integral Code | Effort Estimate |
| :--- | :--- | :--- | :--- |
| **Stage 1: Closed-shell HF GIAO** | `S^B`, `T^B`, `V^B`, `G^B[P]` derivative integrals; `dia_GIAO` operator; direct iterative CPHF solver (remove $O(N^4)$ MO ERI storage); invariant/finite-field tests; PySCF 28-case validation | Add `giao.rs` in `crates/molecular-integrals` with `S^B`, `T^B`, `V^B`, `G^B[P]` (up to $f$ shells, spherical transform) and `dia_GIAO` | **3–4 weeks** |
| **Stage 2: Closed-shell DFT GIAO (GGA & Hybrid)** | Scale exchange in $A^{\text{mag}}$ and $G^B[P]$ by hybrid $c_x$; add GGA current-density/gradient-dependent XC response kernel ($\tau$-dependent terms for meta-GGA deferred); grid derivatives for London phases (pure DFT requires no $G^B[P]$ exchange); validate against `pyscf.prop.nmr.RKS` | Reuse Stage 1 `giao.rs`; add magnetic-field-perturbed XC contraction in `crates/dft-core` | **2–3 weeks** |
| **Stage 3: Chemical Shift Referencing (+ Open-Shell Decision)** | Compute/store TMS reference shieldings ($\delta = \sigma_{\text{TMS}} - \sigma$) per method/basis and print shifts alongside absolute shieldings; keep **ROHF/UHF open-shell NMR out of scope for v1.x** (requires spin-dependent CPHF/CPKS and EPR $g$/hyperfine conventions) | No new 2e integrals for TMS referencing | **1 week** (referencing only) |
| **Stage 4: Solvent Effects (PCM/SMD)** | Add equilibrium/reaction-field solvent contribution to the CPHF magnetic response operator (for C-PCM/IEF-PCM, antisymmetric $P^B$ produces zero electrostatic charge density perturbation, so solvent enters mainly through polarized ground-state orbitals and MOs; verify rigorously) | Depends on validated solvation module (`docs/SOLVATION_AUDIT.md`) | **1 week** |

### First Integral Task Required (Stage 1A — Completed in `v0.2.43`)

1. `compute_giao_one_electron_derivs(basis, atom_positions, z_charges, gauge_origin)` — **implemented** in `crates/molecular-integrals/src/giao.rs` (stores real antisymmetric $\tilde{O}^B = \mathrm{Im}(\partial O/\partial B|_0)$ for $S^B, T^B, V^B$ up to $f$ shells, Cartesian & spherical).
2. `compute_giao_dia_integrals(basis, atom_positions, gauge_origin)` — **implemented** in `crates/molecular-integrals/src/giao.rs` (`dia_GIAO` $h_{N,\alpha\beta}^{mB}$ up to $f$ shells).
3. `compute_giao_fock_deriv_exchange(basis, density_row_major, threshold)` — **remaining** (Stage 1B: Schwarz-screened, `rayon`-parallelized $G^B[P]$ skeleton matrix).

### Stage 1A Verification Results (`crates/molecular-integrals/tests/giao_test.rs`)

- **Antisymmetry & gauge shift (`cc-pVTZ` $\text{H}_2\text{O}$, $n=58$):** `asym(S) = 1.110e-16`, `asym(T) = 1.110e-15`, `asym(V) = 1.332e-15`, `gauge_err(S) = 8.882e-16`, `same_S = 0.000e0`, `same_T = 0.000e0`.
- **Finite-field complex London-orbital check (`12^3` Gauss–Hermite, $h = 10^{-5}$):**
  - `L=0` (`s-s`): `max|dS^B| = 4.787e-13`, `max|dT^B| = 1.219e-12`
  - `L=1` (`p-p`): `max|dS^B| = 2.647e-12`, `max|dT^B| = 2.602e-12`
  - `L=2` (`d-d`): `max|dS^B| = 5.443e-12`, `max|dT^B| = 1.861e-12`
  - `L=3` (`f-f`): `max|dS^B| = 8.193e-12`, `max|dT^B| = 6.459e-12`
- **Single-threaded `def2-TZVP` timings:**
  - $\text{H}_2\text{O}$ ($n=43$): `1e_derivs = 0.003 s`, `dia_GIAO = 0.010 s`
  - Glycine ($n=185$): `1e_derivs = 0.083 s`, `dia_GIAO = 0.701 s`
  - Benzene ($n=222$): `1e_derivs = 0.159 s`, `dia_GIAO = 1.210 s`

### Stage 1B–1D Implementation & Verification (`v0.2.45`)

- **Stage 1B (`compute_giao_fock_deriv_exchange`):** Implemented direct, Schwarz-screened, `rayon`-parallelized $G^B[P]$ skeleton in `crates/molecular-integrals/src/giao.rs` (Cartesian & spherical up to $f$, configurable `exchange_scale` ready for Stage 2 DFT). `H2O`: `6-31G(d)` `asym = 6.661e-16`, `J^B_gauge_err = 5.329e-15`, `0.030 s`; `def2-SVP` `asym = 6.661e-16`, `J^B_gauge_err = 7.994e-15`, `0.043 s`.
- **Stage 1C (Direct iterative PCG CPHF):** Replaced the $O(N^4)$ dense MO-ERI + LU solve in `crates/scf-core/src/nmr.rs` with a direct PCG solver (`DEFAULT_CPHF_MAG_TOL = 1e-8`, orbital-energy-difference preconditioner, antisymmetric exchange contraction).
- **Stage 1D (HF GIAO shieldings):** Wired `compute_nmr_shielding` to **HF GIAO** (keeps `EXPERIMENTAL` banner until PySCF validation rows pass). Prints isotropic, anisotropy, eigenvalues, and full `3x3` tensor in `.log` and `results.json`.
  - **Gauge-origin independence (`H2O/6-31G(d)`, `(0,0,0)` → `(10, -25, 50) Bohr`):** `max tensor diff = 9.390e-7 ppm` (`O = 328.9389 ppm`, `H = 31.8250 ppm`).
  - **Symmetry:** `CH4/6-31G(d)` (`C = 199.8245`, `H = 32.1779 ppm`), `NH3/6-31G(d)` (`N = 261.7524`, `H = 32.7092 ppm`), both `< 1e-4 ppm`.
  - **Lamb limit:** `He/cc-pVTZ`: `iso = 59.8919 ppm`, `dia = 59.8919 ppm`, `para = -0.000e0 ppm`.
  - **Water basis convergence:** `STO-3G` `O=365.692, H=33.674` (`0.125 s`); `6-31G(d)` `O=328.939, H=31.825` (`1.075 s`); `def2-SVP` `O=347.696, H=31.181` (`2.180 s`); `def2-TZVP` `O=332.127, H=31.224` (`15.625 s`).
