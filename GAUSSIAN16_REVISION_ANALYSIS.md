# Gaussian 16 Revision Analysis

**Purpose:** Distinguish features across official Gaussian 16 revisions (`A.03`, `B.01`, `C.01`, `C.02`) and contrast them with the supplied Gaussian 09 Rev. D.01 document (`rel_notes_g09_d01.pdf`), so no revision capabilities are silently mixed.

**Sources:** Official Gaussian 16 release notes and platform documentation (`gaussian.com/relnotes/`, `gaussian.com/g16/g16_plat.pdf`, `gaussian.com/g16/g16win_install.pdf`, `gaussian.com/g16/g16src_install.pdf`), cross-checked via web search on 2026-11-30, plus direct reading of `rel_notes_g09_d01.pdf`.

---

## 1. Chronology & Comparison: Gaussian 09 D.01 vs. Gaussian 16 Revisions

| Version & Revision | Release Period | Key Scientific & Technical Milestones | Platform / Parallel / GPU Notes |
|---|---|---|---|
| **Gaussian 09 Rev. D.01** *(supplied PDF)* | Apr 2013 | TDA for TD-DFT; D3/D3BJ/PFD dispersion; APFD/M11/N12/MN12 functionals; `SuperFineGrid`; calendar basis sets; CM5 charges; NBO6 external interface; `SCF=YQC`. | CPU-only (x86/x64, Power, Mac); Linda 8.2; **no GPU acceleration**. |
| **Gaussian 16 Rev. A.03** *(initial G16 release)* | Late 2016 | **TD-DFT analytic 2nd derivatives** (excited-state IR/Raman/TS/IRC); **EOM-CCSD analytic gradients**; **anharmonic VCD/ROA & FCHT vibronic spectra**; functionals (`MN15`, `MN15-L`, `M08-HX`, `DSD-PBEP86`, `PBE0-DH`); `PM7`; **Generalized Internal Coordinates (`Geom=GIC`)**; default `Int=UltraFine` grid & `10^-12` integral accuracy; in-memory CCSD. | Introduced **Linux-only GPU support** for HF/DFT on **NVIDIA K40 & K80** (Kepler). Windows/macOS remain CPU-only. |
| **Gaussian 16 Rev. B.01** | Mar 2018 | **Excited-state static Raman** (`TD Freq=Raman`); Ciofini DCT diagnostic (`Pop=DCT`); Caricato EOMCC solvation (`SCRF=PTED`); expanded matrix element file (`.mat` / `.rwf` exports); CLI/env equivalents for Link 0 (`%OldChk`, `%OldMatrix`); CCSD & GEDIIS speedups. | Added **NVIDIA P100** (Pascal) GPU support under Linux; dynamic task allocation default in Linda. |
| **Gaussian 16 Rev. C.01** | Mar 2022 | **NBO 7** external integration (`Pop=NBO7`, `NPA7`); **RESP charge constraints** (`Pop=(MK,Resp=N)`); **NEDA** (`NEDA=n`); `Pop=SaveHirshfeld` / `Pop=SaveCM5` for MM; bug fixes for anharmonic Raman/ROA & PM7R6. | Added **NVIDIA V100** (Volta) GPU support (Linux, CUDA 10.0+); requires **Linda 9.2**. |
| **Gaussian 16 Rev. C.02** | Mid/Late 2022 | Compatibility & compiler updates (NVIDIA HPC SDK 21.3); bug fixes. | Added **NVIDIA A100** (Ampere) GPU support (Linux, CUDA 11.2+); native **Apple Silicon (M-series)** CPU binaries on macOS. |

---

## 2. Critical Behavioural Defaults Changed Between G09 and G16

When validating `OpenQC-RS` against published literature or a licensed reference engine, default mismatches are a classic source of discrepancy:
1. **DFT Integration Grid:** G09 defaulted to `FineGrid` `(75,302)`; **G16 defaults to `UltraFine`** `(99,590)` (and supports `SuperFineGrid`).
2. **Two-Electron Integral Cutoff:** G16 tightened default two-electron integral accuracy to **`10^-12`** (vs. `10^-10` in earlier G09 workflows for some steps).
3. **Default Dispersion / Functionals:** G16 introduced `APFD`, `MN15`, `wB97XD` workflows, and `PM7` as built-ins, while retaining G09's `10^-8` RMS density SCF convergence default and `2006 CODATA` constants (with `2014` / updated constants in newer contexts — always verify exact physical constants against our reference!).
4. **GPU Scope in G16:** Even in G16 Rev. C.02, **GPU acceleration is strictly Linux-only, enterprise Tesla/A100-only (12+ GiB VRAM), and limited to HF/DFT SCF, gradients, frequencies, and TD-DFT**. Post-HF (MP2, CCSD) and Windows/macOS runs in G16 are CPU-only. `OpenQC-RS` aims to surpass this by supporting cross-platform GPU acceleration (Windows/Linux/macOS) via capability-aware backends, while keeping CPU FP64 authoritative.

---

## 3. Target Baseline Revision for `OpenQC-RS`

Because `Setup.exe`'s exact revision is unverified and Gaussian 16 Rev. **C.01/C.02** represents the mature documented G16 specification:
- **Primary Capability Target:** Documented **Gaussian 16 (Rev. C.01/C.02 feature baseline)** for input syntax, defaults (`UltraFine` equivalent grid, `10^-8` RMS density SCF convergence, `10^-12` integral screening), and output semantics.
- **Historical Compatibility Notes:** Where G09 D.01 input decks differ (e.g., `FineGrid` vs. `UltraFine`), our input parser will explicitly log the active grid and convergence thresholds rather than guessing silently.

---

## 4. Confidence & Unresolved Questions

- **Confidence:** **High** for official revision milestones from `gaussian.com`; **Medium** on exact minor sub-point bugfix lists not retrieved verbatim from behind authenticated portals.
- **Unresolved:** Exact revision associated with the user's `Setup.exe` (pending audit/approval), and whether the user has access to a licensed G16 C.01/C.02 installation for Phase 3+ black-box comparison.
