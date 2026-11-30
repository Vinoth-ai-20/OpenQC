# Input, Output, and Checkpoint Compatibility Specification

---

## 1. Input Format Compatibility (`.gjf` / `.com`)

Our parser in `input-parser` supports standard Gaussian-style multi-section decks (`--Link1--` separated job steps):

### 1.1 Link 0 Directives (`%`)
- **Supported & Honored:** `%Mem=` (bytes/KB/MB/GB/TB, mapped to memory budget), `%NProcShared=` (mapped to Rayon thread pool size), `%Chk=` (mapped to native `.ochk` + optional `.fchk` emission), `%OldChk=` (restart geometry/MOs from prior checkpoint), `%NoSave`.
- **Recognized & Warned/Rejected:** `%NProcLinda=` (multi-node MPI not yet supported in v1 → clear diagnostic warning or error), `%RWF=` (internal scratch policy), `%KJob=` (explicitly unsupported error).

### 1.2 Route Section (`#`, `#P`, `#T`, `#N`)
Case-insensitive, parenthesized options parser recognizing `Method/Basis`, job types, and modifiers:
- **Example:** `#P B3LYP/6-31G(d) Opt=(Tight) Freq EmpiricalDispersion=GD3BJ SCRF=(PCM,Solvent=Water)`
- **Strict Validation Rule:** Every parsed token must resolve to either:
  1. A **Supported** capability in the active engine version, OR
  2. An **Unsupported** directive → **FAIL FAST before starting SCF** with a clear message naming the exact unsupported keyword (`"Keyword 'CCSD(T)' is not yet supported in OpenQC-RS v0.1; supported methods: RHF, UHF"`), unless a user passes an explicit `--allow-ignored-keywords` diagnostic flag (off by default). **Never silently ignore physics keywords.**
- **Spin-Parity Validation:** Verify `(sum(Z) - charge) % 2 == (multiplicity - 1) % 2` before launching.

### 1.3 Molecule Specification & Additional Sections
- Title line (blank-line terminated).
- Charge and Spin Multiplicity (`0 1`).
- Cartesian coordinates (`El x y z`, optional PDB/ONIOM/fragment metadata or `-1` freeze flag), Z-matrix (`El i r j a k d` with variables/constants block), `Tv` translation vectors (explicitly rejected until PBC is implemented).
- Optional post-geometry blocks parsed when triggered by route keywords: `Geom=Connectivity`, `Opt=ModRedundant`, `Gen` / `GenECP`, `Prop=Read` point grid.

---

## 2. Output Format Specification (`.log` / `.out` + JSON Events)

### 2.1 Honest Identity Policy
- Every output file opens with an explicit **`OpenQC-RS`** banner, version, Git commit/build target, active backend (`CPU Rayon FP64` / `CUDA`), and citation notice.
- It **never** prints `Gaussian 16`, `Gaussian, Inc.`, or impersonates Gaussian link banners (`Entering Link 1...`).

### 2.2 Structured Output Sections (Scientific & Parser-Friendly)
1. **Engine & Hardware Header:** Version, threads, memory budget, backend precision.
2. **Input Summary & Parsed Route AST:** Echoes exact input, resolved basis function count (`NBasis`, Cartesian `6d` vs. spherical `5d`), symmetry point group (or `C1`), charge/multiplicity, nuclear repulsion energy ($E_{\text{nn}}$).
3. **Geometry Table:** Input orientation and standard coordinates (Å).
4. **SCF Iteration Log:** Cycle number, total energy ($E_h$), $\Delta E$, RMS density change ($\Delta P_{\text{rms}}$), Max density change, DIIS error.
5. **SCF Summary:** Exact `SCF Done: E(RHF) = -76.02677... A.U. after 9 cycles` (clearly labeled OpenQC-RS format while exposing stable key lines for standard scientific tooling).
6. **Orbital Energies:** Occupied and virtual $\alpha$/$\beta$ eigenvalues ($E_h$ and $\text{eV}$), HOMO–LUMO gap.
7. **Molecular Properties:** Mulliken/Löwdin charges, dipole moment ($X, Y, Z$, Total in Debye & a.u.).
8. **Gradients / Optimization / Frequencies (Phase 4):** Max/RMS force & displacement, convergence checkboxes (`YES`/`NO`), harmonic frequencies, IR intensities, RRHO thermochemistry.
9. **Termination Line:** `Normal termination of OpenQC-RS` or `Error termination: <reason>` with exit code.

---

## 3. Checkpoint & Volumetric Formats

### 3.1 Native Open Checkpoint (`.ochk`)
- **Format:** Self-describing versioned archive (CBOR or JSON metadata header + IEEE-754 little-endian `f64` binary arrays, or HDF5/Zstd-compressed container) storing:
  - Schema version, engine version, method, basis definition (exact exponents/contractions)
  - Geometry, charge, multiplicity
  - $S$, $H^{\text{core}}$, $C_\alpha, C_\beta$, $\varepsilon_\alpha, \varepsilon_\beta$, $P_\alpha, P_\beta$
  - Optional gradient & Hessian arrays for optimization/frequency restarts.
- **Why not `.chk`?** Gaussian's binary `.chk` is a proprietary, platform/compiler-dependent Fortran binary format. We **never** reverse-engineer `.chk` or claim `.chk` binary compatibility.

### 3.2 Formatted Checkpoint (`.fchk`) Interoperability
- Publicly documented ASCII format (Line 1: Title; Line 2: `SP RHF STO-3G`; followed by typed scalar/array blocks: `I` integer, `R` real `1PE16.8`, `C` string).
- Verified directly against `GaussView-OSS/crates/gaussian-output-parser/src/fchk.rs`, which reads:
  - `Charge`, `Multiplicity`, `Number of electrons`, `Number of alpha electrons`, `Number of beta electrons`
  - `Number of basis functions`, `Number of independent functions`
  - `Atomic numbers`, `Current cartesian coordinates` (Bohr)
  - `Shell types`, `Number of primitives per shell`, `Shell to atom map`, `Primitive exponents`, `Contraction coefficients`, `P(S=P) Contraction coefficients`, `Coordinates of each shell` (needed by MO/cube visualizers!)
  - `Alpha Orbital Energies`, `Beta Orbital Energies`, `Alpha MO coefficients`, `Beta MO coefficients`, `Total SCF Density`
  - `SCF Energy`, `Total Energy`, `Mulliken Charges`, `Dipole Moment`, `Cartesian Gradient`, `Cartesian Force Constants`, `Vib-E2`, `Vib-Modes`.

### 3.3 Volumetric Cube (`.cub` / `.cube`)
- Standard Gaussian ASCII Cube format (Bohr units, `NATOMS > 0` for density/ESP or `NATOMS < 0` for multi-MO grids, `12.6E` / `13.5E` formatting), directly consumable by `GaussView-OSS/crates/volumetric-data` and GaussView.
