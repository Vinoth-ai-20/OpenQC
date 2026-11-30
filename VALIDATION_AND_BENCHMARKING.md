# Scientific Validation and Benchmarking Strategy

**Core Rule:** Scientific correctness precedes performance optimization. Never optimize an unverified algorithm, and never fabricate benchmark numbers.

---

## 1. Open-Source Reference Engines (Black-Box & Mathematical Oracles)

| Reference | License | Role in Validation | Notes |
|---|---|---|---|
| **PySCF** (`github.com/pyscf/pyscf`) | `Apache-2.0` | **Primary oracle** for RHF/UHF/ROHF, DFT (`libxc` + Lebedev grids), MP2, CCSD(T), TD-DFT, gradients, `.fchk`/`.cube` cross-checks | Python API allows automated exact-setting scripts (same geometry, basis JSON, grid, tolerances) in CI! |
| **Psi4** (`github.com/psi4/psi4`) | `LGPL-3.0` | **Secondary oracle** for RHF/UHF, DF-MP2, CCSD(T), frequencies, SAPT/properties | Confirms independent agreement across two distinct integral engines (`libcint` vs. `Libint2`). |
| **Basis Set Exchange** (`molssi-bse/basis_set_exchange`) | `BSD-3-Clause` | **Authoritative basis data** | Guarantees identical exponents & contraction coefficients across `OpenQC-RS`, PySCF, and Psi4. |
| **Licensed Gaussian 16** *(optional, user-supplied)* | Commercial | **Black-box comparison only** | Used strictly via standard `.gjf` → `.log`/`.fchk` I/O comparison when user has a valid license; never required for CI. |

---

## 2. Initial Validation Molecule Suite & Target Tolerances

All initial molecules must be run with **identical** Cartesian geometry (Bohr), basis set (`5d 7f` vs. `6d 10f` matched explicitly!), charge, multiplicity, integral cutoff ($\le 10^{-12}$), and SCF convergence ($\Delta E < 10^{-9}\ E_h$, $\Delta P_{\text{rms}} < 10^{-8}$):

| Molecule | System Type | Why Selected | Key Checks |
|---|---|---|---|
| **$\text{H}_2$** | 2e- closed shell | Minimal analytical sanity check | $E_{\text{HF}}$, $S, T, V_{ne}$, orbital $\varepsilon_1, \varepsilon_2$ |
| **$\text{He}$** | Single atom, 2e- | Zero nuclear repulsion, spherical symmetry | Exact 1s basis test |
| **$\text{H}_2\text{O}$** | Polar bent ($C_{2v}$) | Standard dipole & orbital benchmark | $E_{\text{tot}}$, $\mu_z$, Mulliken charges, gradients, frequencies |
| **$\text{NH}_3$** | Pyramidal ($C_{3v}$) | Lone pair & inversion barrier | $E_{\text{tot}}$, geometry opt, umbrella mode |
| **$\text{CH}_4$** | Tetrahedral ($T_d$) | Degenerate $t_2$ orbitals (tests symmetry/DIIS) | Degenerate orbital eigenvalues, zero dipole |
| **$\text{CO}$** | Polar heteronuclear triple bond | Small dipole sign test (HF vs. DFT!) | Dipole orientation, vibrational frequency |
| **$\text{N}_2$** | Homonuclear triple bond | Tightly bound $\pi$/$\sigma$ orbitals | Symmetry, zero dipole, bond length opt |
| **$\text{HF}$** | Strong dipole, F atom | Tests $p$-function gradients & basis polarization | $E_{\text{tot}}$, dipole, bond stretch frequency |
| **Benzene ($\text{C}_6\text{H}_6$)** | Aromatic ring ($D_{6h}$, 66–114+ basis funcs) | Larger basis, $\pi$-system, ring breathing modes | Schwarz screening, scaling, memory, timing baseline |
| **$\text{O}_2$ (Triplet) / $\text{CH}_3^\bullet$** | Open-shell (`UHF`, mult=3 / mult=2) | Tests spin-polarized $\alpha/\beta$ Fock & $\langle S^2 \rangle$ | $E_{\text{UHF}}$, spin contamination $\langle S^2 \rangle$ |

### Acceptance Tolerances vs. PySCF / Psi4
- **1e- Matrices ($S, T, V_{ne}$):** $\max |A_{ij}^{\text{OpenQC}} - A_{ij}^{\text{PySCF}}| < 10^{-12}$
- **Total RHF/UHF Energy:** $|\Delta E| < 10^{-8}\ E_h$
- **Orbital Energies ($\varepsilon_i$):** $|\Delta \varepsilon_i| < 10^{-7}\ E_h$
- **DFT Energy (matched Lebedev + radial grid + `libxc`):** $|\Delta E| < 10^{-7}\ E_h$ (grid quadrature differences documented explicitly if pruning schemes differ from G16 `UltraFine`)
- **Nuclear Gradients:** $|\Delta (\partial E/\partial R)| < 10^{-6}\ E_h/a_0$ (and vs. central finite difference $< 10^{-6}$)
- **Harmonic Frequencies:** $|\Delta \tilde{\nu}_k| < 0.5\ \text{cm}^{-1}$
- **CPU vs. GPU Parity:** $|\Delta E_{\text{GPU}} - E_{\text{CPU}}| < 10^{-10}\ E_h$

---

## 3. Reproducible Benchmarking Protocol

1. Measure baseline CPU single-thread and multi-thread (`criterion` + wall-clock end-to-end).
2. Implement one optimization (e.g., Schwarz screening, SIMD OS/HGP, cuBLAS `DGEMM`).
3. Re-run the full numerical correctness suite (`cargo test --workspace` + PySCF parity).
4. Record hardware metadata (CPU model, RAM, GPU model, driver, compiler version, thread count, basis size `NBasis`).
5. Never compare wall times across unequal grids, basis sets (`5d` vs `6d`), or convergence thresholds.
