# Quantum Chemistry Theory & Engineering Specification

This document bridges **quantum chemistry equations** and **software engineering requirements** (data structures, complexity, memory, CPU/GPU strategies, tolerances) in accessible language.

---

## 1. Atomic Units & Core Conventions

Quantum chemistry engines compute internally in **Hartree atomic units** ($\hbar = m_e = e = 4\pi\varepsilon_0 = 1$):

- **Length:** $1\ a_0\ (\text{Bohr}) \approx 0.529177210903\ \text{\AA}$ (CODATA 2018; coordinate conversion with `Molecular-Workbench` must verify exact CODATA factor).
- **Energy:** $1\ E_h\ (\text{Hartree}) \approx 627.509474\ \text{kcal/mol} \approx 27.211386\ \text{eV}$.
- **Input Geometry:** Usually provided in Angstroms ($\text{\AA}$) in `.gjf` files and converted immediately to Bohr upon ingestion.

---

## 2. Basis Functions (Gaussian-Type Orbitals, GTOs)

Molecular orbitals $\psi_i(\mathbf{r})$ are expanded as linear combinations of $N$ atomic basis functions $\phi_\mu(\mathbf{r})$:
$$\psi_i(\mathbf{r}) = \sum_{\mu=1}^N C_{\mu i}\,\phi_\mu(\mathbf{r})$$

A **contracted Gaussian function (CGTO)** centered at nucleus $\mathbf{A}$ is a fixed sum of $K$ **primitive Gaussians**:
$$\phi_\mu(\mathbf{r}) = \sum_{p=1}^K d_p \, N_{p}\, (x - A_x)^{l_x}(y - A_y)^{l_y}(z - A_z)^{l_z} \exp\!\left(-\alpha_p |\mathbf{r} - \mathbf{A}|^2\right)$$

- **Cartesian vs. Spherical Harmonics:** A $d$-shell ($l=2$) has 6 Cartesian functions ($x^2, y^2, z^2, xy, xz, yz$) or 5 real spherical harmonic functions ($5d$, dropping the $r^2$ $s$-contaminant). Similarly $f$-shells have 10 Cartesian vs. 7 spherical (`7f`). **Pople** sets (`6-31G(d)`) historically default to `6d 10f` in Gaussian (except `6-311G` which uses `5d 7f`), while **Dunning** (`cc-pVnZ`) and **def2** sets always use `5d 7f`. Mixing `5d` vs `6d` causes $mE_h$ errors!

---

## 3. Molecular Integrals

### 3.1 One-Electron Integrals ($O(N^2)$ storage & compute)

1. **Overlap matrix:** $S_{\mu\nu} = \int \phi_\mu(\mathbf{r}) \phi_\nu(\mathbf{r})\,d\mathbf{r}$
2. **Kinetic energy matrix:** $T_{\mu\nu} = \int \phi_\mu(\mathbf{r}) \left(-\frac{1}{2}\nabla^2\right) \phi_\nu(\mathbf{r})\,d\mathbf{r}$
3. **Nuclear attraction matrix:** $V_{\mu\nu}^{\text{nuc}} = -\sum_{A=1}^{N_{\text{atoms}}} Z_A \int \frac{\phi_\mu(\mathbf{r})\phi_\nu(\mathbf{r})}{|\mathbf{r}-\mathbf{R}_A|}\,d\mathbf{r}$
4. **Core Hamiltonian:** $H^{\text{core}}_{\mu\nu} = T_{\mu\nu} + V_{\mu\nu}^{\text{nuc}}$

### 3.2 Two-Electron Repulsion Integrals (ERIs, $O(N^4)$ formal scaling)

$$(\mu\nu|\lambda\sigma) = \iint \frac{\phi_\mu(\mathbf{r}_1)\phi_\nu(\mathbf{r}_1)\,\phi_\lambda(\mathbf{r}_2)\phi_\sigma(\mathbf{r}_2)}{|\mathbf{r}_1 - \mathbf{r}_2|}\,d\mathbf{r}_1\,d\mathbf{r}_2$$

- **8-fold permutational symmetry:** $(\mu\nu|\lambda\sigma) = (\nu\mu|\lambda\sigma) = (\mu\nu|\sigma\lambda) = (\lambda\sigma|\mu\nu) = \dots$ reduces storage/compute by up to $8\times$.
- **Schwarz Screening:** $|(\mu\nu|\lambda\sigma)| \le Q_{\mu\nu}\,Q_{\lambda\sigma}$ where $Q_{\mu\nu} = \sqrt{(\mu\nu|\mu\nu)}$. For large molecules, this reduces asymptotically evaluated shell quartets from $O(N^4)$ toward $O(N^2)$.
- **Evaluation algorithms:** Obara-Saika (OS), Head-Gordon-Pople (HGP), McMurchie-Davidson (MD), Rys quadrature (for high angular momentum $L \ge 2$).
- **Density Fitting (RI):** Approximates $(\mu\nu|\lambda\sigma) \approx \sum_{PQ} (\mu\nu|P)(P|Q)^{-1}(Q|\lambda\sigma)$, reducing 4-center ERI bottlenecks to $O(N^3)$ tensor contractions (ideal for BLAS & GPUs).

---

## 4. Restricted & Unrestricted Hartree-Fock (RHF / UHF)

### 4.1 Governing Equations (Roothaan-Hall)

For a closed-shell molecule with $N_{\text{occ}} = N_e / 2$ doubly occupied orbitals:

- **Density Matrix:** $P_{\mu\nu} = 2 \sum_{i=1}^{N_{\text{occ}}} C_{\mu i} C_{\nu i}$
- **Fock Matrix:**
  $$F_{\mu\nu} = H^{\text{core}}_{\mu\nu} + \sum_{\lambda\sigma} P_{\lambda\sigma} \left[ (\mu\nu|\lambda\sigma) - \frac{1}{2}(\mu\lambda|\nu\sigma) \right] = H^{\text{core}}_{\mu\nu} + J_{\mu\nu}[P] - \frac{1}{2}K_{\mu\nu}[P]$$

- **Generalized Eigenvalue Problem:** $F C = S C \varepsilon$
  Solved by transforming with $X = S^{-1/2}$ (symmetric or canonical orthogonalization dropping near-zero eigenvalues $< 10^{-7}$):
  $$F' = X^T F X, \quad F' C' = C' \varepsilon, \quad C = X C'$$

- **Electronic Energy + Nuclear Repulsion:**
  $$E_{\text{HF}} = \frac{1}{2} \operatorname{Tr}\!\left[P (H^{\text{core}} + F)\right] + \sum_{A < B} \frac{Z_A Z_B}{|\mathbf{R}_A - \mathbf{R}_B|}$$

- **DIIS Acceleration (Pulay):** Minimizes orbital gradient residual $e_k = F_k P_k S - S P_k F_k$ (in orthonormal basis $X^T e_k X$) as a linear combination of the last $m \le 8$ Fock matrices, dramatically stabilizing and accelerating SCF convergence.

### 4.2 UHF (Open-Shell)

Uses separate spin densities $P^\alpha, P^\beta$ ($P = P^\alpha + P^\beta$), coupled via Coulomb $J[P^\alpha + P^\beta]$ and spin-pure exchange $K[P^\alpha], K[P^\beta]$:
$$F^\alpha = H^{\text{core}} + J[P] - K[P^\alpha], \qquad F^\beta = H^{\text{core}} + J[P] - K[P^\beta]$$
Reports spin expectation value $\langle \hat{S}^2 \rangle = S(S+1) + N_\beta - \operatorname{Tr}(P^\alpha S P^\beta S)$.

### 4.3 Complexity & Hardware Profile

- **Data Dependencies:** Basis + geometry → 1e integrals → $X = S^{-1/2}$ → Initial guess (`Hcore` or SAD superposition of atomic densities) → SCF loop (Fock build $O(N^4)$ or $O(N^2)$ screened → DIIS → $O(N^3)$ eigensolve) → Properties.
- **CPU Strategy:** `rayon` parallel shell-quartet Fock builds with thread-local Fock accumulators; `faer`/BLAS `dgemm` & `dsyevd`.
- **GPU Strategy:** Offload $J/K$ contractions and dense $O(N^3)$ `dgemm`/eigensolve (only when $N$ is large enough to amortize PCIe transfer, and FP64 is supported).

---

## 5. Density Functional Theory (Kohn-Sham DFT)

Replaces $- \frac{1}{2}K$ (partially or fully) with an exchange-correlation potential evaluated on a 3D numerical quadrature grid $\{(\mathbf{r}_g, w_g)\}$:
$$E_{\text{KS}} = E_{\text{T}} + E_{\text{ne}} + E_{\text{J}} + c_X E_X^{\text{HF}} + E_{\text{xc}}[\rho, \nabla\rho, \tau] + E_{\text{disp}} + E_{\text{nuc}}$$
$$V^{\text{xc}}_{\mu\nu} = \sum_{g} w_g \left[ \frac{\partial \varepsilon_{\text{xc}}}{\partial \rho} \phi_\mu(\mathbf{r}_g)\phi_\nu(\mathbf{r}_g) + 2 \frac{\partial \varepsilon_{\text{xc}}}{\partial \gamma} \nabla\rho(\mathbf{r}_g)\cdot \nabla(\phi_\mu\phi_\nu)(\mathbf{r}_g) + \dots \right]$$

- **Grids:** Atom-centered spherical shells (radial Euler-Maclaurin/Mura-Knowles × angular Lebedev) combined smoothly via Becke's fuzzy Voronoi cell weights $w_A(\mathbf{r})$.
- **Dispersion ($E_{\text{disp}}$):** Grimme D3/D3BJ adds pairwise $C_6/R^6 + C_8/R^8$ damped terms (plus optional 3-body Axilrod-Teller-Muto) purely from atomic coordinates ($O(N_{\text{atoms}}^2)$, negligible cost).
- **GPU Opportunity:** Grid quadrature ($\phi_\mu(\mathbf{r}_g)$ batch evaluation + `dgemm` density contraction + `V_xc` assembly) is **embarrassingly parallel** over grid point batches and maps cleanly to GPU compute!

---

## 6. Post-HF Correlation (MP2 & CCSD(T)) & Excited States (CIS / TD-DFT)

- **MP2:** Transforms $(ia|jb)$ integrals from AO to MO basis ($O(N^5)$ with 4 quarter-transformations, or $O(N^4)$ with RI-MP2):
  $$E_{\text{MP2}} = \sum_{i,j \in \text{occ}} \sum_{a,b \in \text{virt}} \frac{(ia|jb)\,[2(ia|jb) - (ib|ja)]}{\varepsilon_i + \varepsilon_j - \varepsilon_a - \varepsilon_b}$$

- **CCSD / CCSD(T):** Solves nonlinear amplitude equations for singles $t_i^a$ ($O(N^5)$) and doubles $t_{ij}^{ab}$ ($O(N^6)$); perturbative $(T)$ triples scales as $O(N^7)$ via dense `DGEMM` blocks.
- **TD-DFT / CIS:** Solves Casida's non-Hermitian eigenvalue problem $\begin{pmatrix} A & B \\ B & A \end{pmatrix}\begin{pmatrix} X \\ Y \end{pmatrix} = \omega \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}\begin{pmatrix} X \\ Y \end{pmatrix}$ (or Hermitian $A X = \omega X$ under Tamm-Dancoff `TDA`) via iterative Davidson trial vectors without forming the full $(N_{\text{occ}} N_{\text{virt}})^2$ matrix.

---

## 7. Analytical Gradients, Geometry Optimization, Frequencies & Solvation

- **Nuclear Gradients ($\nabla_{\mathbf{R}} E$):** Via Hellmann-Feynman + Pulay (basis functions move with nuclei!):
  $$\frac{\partial E}{\partial X_A} = \operatorname{Tr}\!\left(P \frac{\partial H^{\text{core}}}{\partial X_A}\right) + \frac{1}{2}\operatorname{Tr}\!\left(P \frac{\partial G(P)}{\partial X_A}\right) - \operatorname{Tr}\!\left(W \frac{\partial S}{\partial X_A}\right) + \frac{\partial V_{\text{nn}}}{\partial X_A}$$
  where $W_{\mu\nu} = 2\sum_i \varepsilon_i C_{\mu i} C_{\nu i}$ is the energy-weighted density matrix.

- **Redundant Internal Coordinates:** Bonds, angles, dihedrals mapped via Wilson $B$-matrix ($B_{q x} = \partial q / \partial x$). Step computed in internal space via RFO/L-BFGS + trust radius, then iteratively projected back to Cartesians.
- **Harmonic Frequencies & Thermochemistry:** Diagonalize mass-weighted projected Hessian $F_{mw} = M^{-1/2} P_{\text{TR}} H P_{\text{TR}} M^{-1/2}$ → $\tilde{\nu}_k = \frac{1}{2\pi c}\sqrt{\lambda_k}$; RRHO partition functions give ZPVE, $H(T)$, $S(T)$, $G(T)$.
- **PCM Solvation:** Discretizes solvent-accessible molecular surface into Lebedev spheres with Gaussian-smoothed switching (SwiG) to guarantee $C^1$-smooth analytical gradients, solving $K q = -V_{\text{solute}}$ for apparent surface charges $q$.
