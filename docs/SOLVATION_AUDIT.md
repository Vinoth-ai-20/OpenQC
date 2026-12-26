# Solvation Audit

This document audits OpenQC's continuum solvation implementation (`crates/solvation`, `crates/input-parser`, `crates/job-runner`, `crates/output-writer`) as of `v0.2.33`.

## A1. Implemented Models and Conventions

### Electrostatic Models (`crates/solvation/src/lib.rs`)

All electrostatic models use Lange–Herbert Switching/Gaussian (SwiG) surface tessellation with Lebedev spherical grids per atom and symmetrized reaction matrix:

$$M_{\text{sym}} = \frac{1}{2}\left(K^{-1}R + (K^{-1}R)^T\right)$$

- Surface charges: $q_{\text{sym}} = M_{\text{sym}} V_{\text{tot}}$, where $V_{\text{tot},k} = V_{\text{nuc},k} - \mathrm{Tr}(P_{\text{tot}} B_k)$
- Electrostatic solvation energy: $E_{\text{PCM}} = \frac{1}{2} q_{\text{sym}}^T V_{\text{tot}}$
- Fock matrix addition: $(V_{\text{PCM}})_{\mu\nu} = -\sum_k q_{\text{sym},k} (B_k)_{\mu\nu}$
- Units: internal Bohr and Hartree (`E_h`). Radii are converted from Ångström via `ANGSTROM_TO_BOHR`.

| Model | `PcmKind` | Scaling $f(\varepsilon)$ | Matrix $K$ | Matrix $R$ | Cavity Radii |
| :--- | :--- | :--- | :--- | :--- | :--- |
| C-PCM | `Cpcm` | $(\varepsilon - 1) / \varepsilon$ | $S$ | $-f(\varepsilon) I$ | `1.2 * modified_bondi_bohr(Z)` |
| COSMO | `Cosmo` | $(\varepsilon - 1) / (\varepsilon + 0.5)$ | $S$ | $-f(\varepsilon) I$ | `1.2 * modified_bondi_bohr(Z)` |
| IEF-PCM | `IefPcm` | $(\varepsilon - 1) / (\varepsilon + 1)$ | $S - \frac{f(\varepsilon)}{2\pi} D A S$ | $-f(\varepsilon)\left(I - \frac{1}{2\pi} D A\right)$ | `1.2 * modified_bondi_bohr(Z)` |
| SMD (experimental) | `Smd` | $(\varepsilon - 1) / (\varepsilon + 1)$ | Same as IEF-PCM | Same as IEF-PCM | `smd_intrinsic_coulomb_radius_bohr(Z)` |

Cavity and tessellation details:

- Default Lebedev order: `302` (`xi_for_lebedev` supports `50, 110, 194, 302, 590`).
- Default van der Waals scaling: `vdw_scale = 1.2` (except `Smd`, which uses unscaled intrinsic Coulomb radii).
- Switching function: quintic polynomial $f(x) = x^3(10 - 15x + 6x^2)$ on $x = (d - r_{\text{in}})/r_{\text{sw}}$ with $r_{\text{sw}} = R \sqrt{14/N_g}$.
- Gaussian charge exponents: $\xi_k = \xi(N_g) / (R_k \sqrt{w_k})$ using Lange & Herbert (J. Chem. Phys. 122, 194110, 2005) Table II constants.
- Non-equilibrium solvation: **not implemented**. The route parser previously accepted `nonequilibrium`, `externaliteration`, `read`, `dipole`, `onsager`, `scipcm`, `radii=`, and `surface=` silently with no effect.

### Built-In Solvents (298 K)

`PcmConfig::resolve_solvent` defines 23 solvents: `Water` (78.3553), `Methanol` (32.613), `Ethanol` (24.852), `Acetonitrile` (35.688), `DMSO` (46.826), `Chloroform` (4.7113), `Dichloromethane` (8.93), `THF` (7.4257), `Acetone` (20.493), `Toluene` (2.3741), `Benzene` (2.2706), `Cyclohexane` (2.0165), `CCl4` (2.2280), `Heptane` (1.9113), `Hexane` (1.8819), `DiethylEther` (4.2400), `DMF` (37.219), `Pyridine` (12.978), `AceticAcid` (6.2528), `Fluorobenzene` (5.42), `Chlorobenzene` (5.6968), `Aniline` (6.8882), and `Nitromethane` (36.562).

### Log and JSON Output

- SCF logs report total electronic + solvation energy through `scf-core` / `dft-core`.
- `append_smd_section` in `crates/output-writer/src/log_writer.rs` prints `SASA` and `G_CDS`.
- `json_payload["pcm"]` (`kind`, `solvent`, `eps`, `n_tesserae`) is currently emitted only for `Rhf` and `Dft` paths.

## A2. Method × Job Support Matrix (Before Part B Guards)

| Method | SP | Force / Opt / Freq / IRC / Scan | Notes / Defects Found |
| :--- | :--- | :--- | :--- |
| `RHF` | Supported | Blocked for C-PCM/IEF-PCM/COSMO; **broken for SMD** | SMD allowed through with `smd_cds_gradient` only; electrostatic derivative omitted. |
| `UHF` | Supported | Blocked for non-SMD; **broken for SMD** | `json_payload["pcm"]` omitted. |
| `ROHF` | Supported | Blocked for non-SMD; **broken for SMD** | `json_payload["pcm"]` omitted. |
| `RKS` / `UKS` | Supported | Blocked for non-SMD; **broken for SMD** | SMD omits electrostatic derivative. |
| `RMP2` | Partial (HF-polarized only) | Blocked for non-SMD; **broken for SMD** | No post-SCF PCM linear-response/perturbation coupling. |
| `UMP2` | Partial (HF-polarized only) | Blocked | `json_payload["total_energy_ha"]` not updated after SMD CDS addition. |
| `CCSD` / `CCSD(T)` | Partial (HF-polarized only) | Blocked | `apply_post_scf_properties` not called; SMD CDS silently dropped. |
| `CASSCF` | Partial (HF-polarized only) | Blocked | `apply_post_scf_properties` not called; SMD CDS silently dropped. |
| `CIS` / `TD-DFT` | Partial (ground-state polarized only) | Blocked | No linear-response/state-specific solvent term; SMD CDS silently dropped. |
| `NMR` | **Unsupported with SCRF** | N/A | CPHF magnetic shielding omits solvent response. |
| `Pop` (Mulliken/CHELPG/MK/NBO) | Supported (uses polarized density) | N/A | Valid for SCF reference densities. |

Critical silent defects identified:

1. **SMD silent fallback to Water**: In `crates/job-runner/src/lib.rs:1820`, any solvent not in the 14-entry `SmdSolventDescriptors` table (including 9 built-in PCM solvents and custom `Eps=...`) silently used Water CDS descriptors with the requested dielectric constant.
2. **SMD missing electrostatic gradient**: `ensure_gradient_supported` allowed `PcmKind::Smd` through to gradient jobs, adding only `smd_cds_gradient` while silently omitting the IEF-PCM electrostatic nuclear derivative.
3. **Ignored SCRF options**: `parse_scrf_options` silently accepted `read`, `dipole`, `onsager`, `scipcm`, `externaliteration`, `nonequilibrium`, `radii=`, and `surface=`.
4. **Post-SCF / excited-state SCRF**: `CCSD`, `CASSCF`, `CIS`, `TD-DFT`, `MP2`, `UMP2`, and `NMR` do not implement solvent response coupling beyond polarizing the ground-state SCF orbitals (and `CCSD`/`CASSCF`/`CIS`/`TD-DFT` dropped SMD CDS completely).

## A3. Analytic Solvent Nuclear Gradient Formulas Needed

For the SwiG PCM electrostatic energy:

$$E_{\text{PCM}} = \frac{1}{2} q^T V = \frac{1}{2} V^T M_{\text{sym}} V$$

the nuclear derivative with respect to nuclear coordinate $x_A$ is:

$$\frac{\partial E_{\text{PCM}}}{\partial x_A} = q^T \frac{\partial V}{\partial x_A} + \frac{1}{2} q^T \left( R^{-1} \frac{\partial K}{\partial x_A} - \frac{\partial R}{\partial x_A} \right) \tilde{q}$$

(or equivalently in terms of the symmetrized matrix $M_{\text{sym}} = \frac{1}{2}(K^{-1}R + R^T K^{-T})$):

$$\frac{\partial E_{\text{PCM}}}{\partial x_A} = q^T \frac{\partial V_{\text{nuc}}}{\partial x_A} - \mathrm{Tr}\!\left(P \sum_k q_k \frac{\partial B_k}{\partial x_A}\right) + \frac{1}{2} q^T \frac{\partial M_{\text{sym}}}{\partial x_A} V$$

Required derivative terms:

1. **Solute–surface-charge potential derivative**:
   - Nuclear part: $\partial V_{\text{nuc},k}/\partial x_A$ (direct nuclear derivative plus tessera position derivative $\partial s_k/\partial x_A$ for moving cavity centers).
   - Electronic 3-center integral part: $\langle \partial \mu/\partial x_A | \mathrm{erf}(\xi_k |r - s_k|)/|r - s_k| | \nu \rangle$ and the tessera-center Hellmann–Feynman derivative with respect to $s_k$.
2. **SwiG cavity-derivative terms** ($\partial S/\partial x_A$, $\partial D/\partial x_A$, $\partial A/\partial x_A$):
   - Derivative of the switching function $F_k = \prod_{B \ne A} f(x_{kB})$ appearing on the diagonal of $S$ ($S_{kk} = \xi_k \sqrt{2/\pi} / F_k$) and in the tessera area $A_k = w_k R_k^2 F_k$.
   - Derivative of the off-diagonal erf-screened Coulomb matrix $S_{kl}$ and normal-derivative matrix $D_{kl}$ with respect to tessera displacements $\partial s_k/\partial x_A$.
   - For IEF-PCM/SMD, product-rule derivatives of $K = S - \frac{f(\varepsilon)}{2\pi} D A S$ and $R = -f(\varepsilon)(I - \frac{1}{2\pi} D A)$.

## E2. Gradient Status and Analytic Implementation Plan

- **E1 (Implemented in `v0.2.36`):** Central-difference numerical solvation gradient fallback for `C-PCM`, `IEF-PCM`, and `COSMO` (`2×3N` solvated SCF evaluations with orbital reuse; step controlled by `OPENQC_SOLV_GRAD_STEP`, default `0.005` Bohr). `SMD` remains blocked until its electrostatic derivative is implemented and validated.
- **E2 (Analytic Plan):**

1. Store tessera metadata (`atom_index`, `grid_coords`, `norm_vecs`, `weights`, `switch_funs`, `charge_exps`, `areas`, `r_in`, `r_sw`) on `PcmSolver`.
2. Add 3-center Gaussian-charge AO derivative integrals in `crates/molecular-integrals` (both bra/ket basis-center derivatives and tessera-center derivatives using Boys $F_1$).
3. Implement `PcmSolver::compute_gradient(&self, molecule, basis, total_density, q_sym)` starting with C-PCM/COSMO (symmetric $K = S$, diagonal $R$), then extend to IEF-PCM/SMD using the adjoint vector $q^{\dagger} = K^{-T} (R^T V_{\text{tot}} / 2)$.
4. Verify analytic gradient against central finite differences ($\Delta = 10^{-4}\,a_0$) on water, formamide, and `Na+` / `Cl-` to $< 10^{-7}\,E_h/a_0$.

## F1. SMD Audit Summary (Experimental)

- Status: remains in `EXPERIMENTAL_METHODS` (`crates/input-parser/src/lib.rs`).
- Descriptor table (`crates/solvation/src/smd.rs`): 14 solvents (`water`, `methanol`, `ethanol`, `acetonitrile`, `dmso`, `thf`, `acetone`, `dichloromethane`, `chloroform`, `toluene`, `benzene`, `cyclohexane`, `hexane`, `dmf`). Values are inline constants referencing Marenich, Cramer & Truhlar (J. Phys. Chem. B 113, 6378–6396, 2009); they are **not** yet validated against an external reference implementation (e.g., Q-Chem/Gaussian/NWChem/GAMESS).
- Intrinsic Coulomb radii: explicitly tabulated for `H, C, N, O, F, Si, P, S, Cl, Br, I` (`Z = 1, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53`); other elements fall back to `modified_bondi_bohr(Z) / 1.2` or `1.85` Å.
- SASA quadrature: 194-point Fibonacci sphere with quintic switching width `0.08` Å and probe radius `0.4` Å.
- Incomplete tension terms:
  - Aqueous H atomic tension (`water_atomic_tension`, line 433) contains a placeholder `48.69 + (-48.69) * 0.0` instead of the full O/N-neighbor switching term.
  - Non-aqueous `molecular_tension` contains a `+ 0.0` placeholder note for $\beta^2$.
- Conclusion: SMD is **not** production-validated and must stay labeled `SMD (experimental)` in logs and docs until verified against external reference energies.
