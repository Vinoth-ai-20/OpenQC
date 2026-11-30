# Scientific Feature Matrix (Categories A–J)

This matrix maps Gaussian 16's documented scientific capabilities across Categories **A–J** into concrete implementation tiers (**MVP / Phase 3**, **Core / Phase 4**, **Extended / Phase 5+**), specifying CPU/GPU suitability and validation targets.

---

## Category A: Molecular Electronic Structure

| Capability | G16 Keyword(s) | Priority Tier | Numerical / Algorithmic Core | Validation Reference |
|---|---|---|---|---|
| **Restricted Hartree-Fock (RHF)** | `RHF`, `HF` | **DONE (Phase 3)** | Fock build ($J - \frac{1}{2}K$), symmetric/canonical orthogonalization, DIIS, SCF | PySCF (Verified) |
| **Unrestricted Hartree-Fock (UHF)** | `UHF` | **DONE (Phase 4a)** | Separate $\alpha/\beta$ Fock matrices, spin contamination $\langle S^2 \rangle$, `Guess=Mix` | PySCF (Verified) |
| **Restricted Open-Shell HF (ROHF)** | `ROHF` | **DONE (Phase 4 Ext)** | Roothaan/Guest-Saunders effective Fock operator, constrained DIIS, exact $\langle S^2 \rangle$ | PySCF (Verified) |
| **Kohn-Sham DFT (RKS / UKS)** | `SVWN5`, `PBE`, `BLYP`, `B3LYP`, `PBE0` | **DONE (Phase 4b)** | Pure-Rust LDA/GGA/Hybrid XC functionals on Becke-Lebedev-Treutler `(99,590)` grids | PySCF (Verified) |
| **Semi-Empirical (PM6, PM7, xTB)** | `PM6`, `PM7`, `DFTB` | **Deferred / Optional** | NDDO / tight-binding Hamiltonians (low priority vs. ab initio) | Mopac / xTB |
| **Møller-Plesset (MP2)** | `MP2` | **DONE (Phase 4d)** | 4-index AO→MO integral transformation, $O(N^5)$ Restricted MP2 (`UMP2` deferred) | PySCF (Verified) |
| **Higher MPn (MP3, MP4)** | `MP3`, `MP4(SDQ/SDTQ)` | **Phase 8+** | $O(N^6)$–$O(N^7)$ tensor contractions | Psi4 |
| **Coupled Cluster (CCSD, CCSD(T))** | `CCD`, `CCSD`, `CCSD(T)` | **Phase 8+** | $T_1, T_2$ amplitude equations, DIIS, perturbative $(T)$ triples $O(N^7)$ | PySCF, Psi4 |
| **Configuration Interaction (CIS)** | `CIS` | **DONE (Phase 4d)** | Exact / Davidson eigensolver on singlet singly excited determinants + oscillator strengths | PySCF (Verified) |

---

## Category B: Molecular Integrals

| Capability | Priority Tier | Strategy | CPU / GPU Suitability |
|---|---|---|---|
| **1e- Overlap ($S$), Kinetic ($T$), Nuclear Attraction ($V_{ne}$)** | **MVP (Phase 3)** | Obara-Saika / McMurchie-Davidson or `libcint` FFI (`cint1e_ovlp`, `kin`, `nuc`) | CPU (fast $O(N^2)$) |
| **2e- Electron Repulsion Integrals (ERIs)** | **MVP (Phase 3)** | `libcint` / pure-Rust Obara-Saika + Head-Gordon-Pople for Cartesian & Spherical GTOs | CPU (`rayon` + SIMD) → GPU (Phase 5) |
| **Integral Screening (Schwarz)** | **MVP / Phase 4a** | $|(\mu\nu|\lambda\sigma)| \le \sqrt{(\mu\nu|\mu\nu)} \sqrt{(\lambda\sigma|\lambda\sigma)}$ | Essential for CPU & GPU |
| **Integral-Direct SCF** | **Phase 4a** | Recompute ERIs on the fly per SCF step (avoids $O(N^4)$ disk/RAM) | High arithmetic intensity → ideal for GPU |
| **Density Fitting / RI-J / RI-JK** | **Phase 4b** | Auxiliary basis $(P|Q)^{-1/2} (P|\mu\nu)$ reduces 4-center to 3-center ERIs | Massive speedup on CPU & GPU |

---

## Category C: Basis Sets

| Family | Priority Tier | Source & Validation |
|---|---|---|
| **Pople Minimal & Split-Valence:** `STO-3G`, `3-21G`, `6-31G`, `6-31G(d)`, `6-31G(d,p)`, `6-31+G(d,p)`, `6-311G(d,p)` | **MVP (Phase 3) → Phase 4a** | Basis Set Exchange (BSD-3-Clause) JSON; verify Cartesian (`6d 10f`) vs. Spherical (`5d 7f`) defaults! |
| **Karlsruhe `def2`:** `def2-SVP`, `def2-TZVP`, `def2-QZVP` (+ `/J`, `/JK` aux sets) | **Phase 4a–4b** | Basis Set Exchange; always spherical (`5d 7f`) |
| **Dunning Correlation-Consistent:** `cc-pVDZ`, `cc-pVTZ`, `aug-cc-pVDZ` | **Phase 4b** | Basis Set Exchange; always spherical (`5d 7f`) |
| **General Basis Input (`Gen`, `GenECP`) & ECPs** | **Phase 4c** | Custom parser + `libecpint` (MIT) for Stuttgart/LANL2DZ ECPs |

---

## Category D: Density Functional Theory (DFT)

- **Milestone 1 (Phase 4a):** LDA (`SVWN`), GGA (`PBE`, `BLYP`, `BP86`), Global Hybrids (`B3LYP`, `PBE0`) via `libxc` (MPL-2.0) or clean-room pure-Rust functional subset.
- **Milestone 2 (Phase 4b):** Meta-GGA (`TPSS`, `M06-L`, `M06-2X`, `MN15`), Range-Separated Hybrids (`CAM-B3LYP`, `LC-wPBE`, `wB97X-D`) via `erf(omega*r)/r` attenuated ERIs.
- **Milestone 3 (Phase 4c & 4 Ext — DONE):** Numerical Grids (`Coarse`, `Medium`, `Fine`, `UltraFine` `(99,590)` Becke-Lebedev-Treutler), DFT analytical nuclear gradients (verified vs PySCF), and clean-room Grimme `D3(BJ)` dispersion energy & analytical gradient (`-D3`, `-D3BJ`, `EmpiricalDispersion=GD3BJ`; finite-difference verified $< 10^{-9}\ E_h/a_0$).

---

## Category E: Geometry Optimization

| Capability | Priority Tier | Details |
|---|---|---|
| **Analytical Nuclear Gradients (HF / DFT)** | **Phase 4b** | Derivative 1e-/2e- integrals + Pulay force + XC grid weight derivatives |
| **Numerical Gradients (Finite Difference)** | **Phase 4a (Verification)** | Central finite difference ($\Delta x \approx 10^{-4}\ a_0$) to validate analytical gradients |
| **Cartesian & Redundant Internal Coordinates** | **Phase 4b** | Wilson $B$-matrix, generalized inverse $B^+$, back-transformation $x_{k+1}$ |
| **Optimization Algorithms** | **Phase 4b–4c** | L-BFGS / Rational Function Optimization (RFO) with trust radius; TS Berny/P-RFO; QST2/QST3; `Opt=ModRedundant` constraints & frozen atoms |
| **IRC (`IRC`)** | **Phase 4d** | Fukui reaction path following (EulerPC / Gonzalez-Schlegel) |

---

## Category F: Vibrational Analysis

- **Phase 4c:** Analytical or semi-numerical (central difference of analytical gradients) Cartesian Hessian $H_{ij} = \partial^2 E / \partial X_i \partial X_j$; projection of 6 (or 5) translational/rotational modes; mass-weighted Hessian diagonalization; harmonic frequencies ($\text{cm}^{-1}$), normal modes, zero-point energy, IR intensities (via dipole derivatives $\partial \mu / \partial X$).
- **Phase 4d+:** Raman activities (polarizability derivatives), isotopic substitution (note: `GaussView-OSS/crates/vibration-viewer` already handles isotopologue mass-weighted re-diagonalization!), frequency scaling.

---

## Category G: Molecular Properties

- **MVP (Phase 3):** Mulliken population analysis, electronic & nuclear dipole moment ($\mu_x, \mu_y, \mu_z$, Debye & a.u.), HOMO/LUMO & orbital energies.
- **Phase 4b–4d:** Quadrupole/multipole moments, Löwdin/Hirshfeld/CM5/ESP (MK, CHelpG, RESP) charges, spin densities ($\rho_\alpha - \rho_\beta$), Mayer bond orders, polarizabilities (CPHF/CPKS), volumetric evaluation (MO, density, ESP) for `.cub` export.

---

## Category H: Excited States & Advanced Methods

- **Phase 4d & 4 Ext (DONE):** `CIS` and singlet `TD-DFT` (both full Casida `RPA` and Tamm-Dancoff `TDA`) via subspace eigensolver; vertical excitation energies, transition dipole moments, oscillator strengths $f$, UV-Vis electronic spectra (verified vs PySCF `SVWN5`, `B3LYP`, `PBE0`).
- **Phase 8+:** TD-DFT excited-state analytical gradients, EOM-CCSD.

---

## Category I: Solvation & Environmental Models

- **Phase 4 Ext (DONE):** Continuum solvation via **SwiG C-PCM / IEF-PCM / COSMO** (302-point Lebedev smooth switching-Gaussian surface tessellation + apparent surface charges inside SCF, `SCRF=(CPCM|IEFPCM|COSMO,Solvent=...,Eps=...)`; verified vs PySCF).
- **Phase 8+:** `SMD` non-electrostatic cavitation/dispersion terms; external point-charge fields (`Charge` keyword).

---

## Category J: Thermochemistry

- **Phase 4c:** Rigid-rotor harmonic-oscillator (RRHO) statistical mechanics at user temperature $T$ (default `298.15 K`) and pressure $P$ (default `1 atm`):
  - Zero-Point Vibrational Energy (ZPVE)
  - Thermal correction to Energy ($E_{\text{corr}}$), Enthalpy ($H = E + k_B T$), Entropy ($S_{\text{trans}} + S_{\text{rot}} + S_{\text{vib}} + S_{\text{elec}}$), Gibbs Free Energy ($G = H - T S$).
