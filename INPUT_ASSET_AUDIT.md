# Input Asset Forensic Audit (`Setup.exe` and `rel_notes_g09_d01.pdf`)

**Audit Date:** 2026-11-30  
**Strict Boundary Compliance:** Neither `Setup.exe` nor `rel_notes_g09_d01.pdf` was executed, extracted, decompiled, or modified. All observations derive strictly from non-destructive file hashing, PE header/resource/certificate parsing via REA MCP and read-only Python/PowerShell inspection, and direct PDF reading.

---

## 1. Supplied Executable: `D:\Projects\Gaussian16-OSS\Setup.exe`

### 1.1 File Metadata & Cryptographic Identity
| Property | Observed Value | Tool / Evidence |
|---|---|---|
| **File Path** | `D:\Projects\Gaussian16-OSS\Setup.exe` | Filesystem |
| **File Size** | `497,694,138` bytes (~474.64 MiB) | `Get-Item` & REA |
| **SHA-256** | `043B69157622B59788B340169FB6CA1F7B9687C996550BE7751922E9CF1BF314` | `Get-FileHash` & REA |
| **LastWriteTimeUtc** | `2016-12-04T10:03:28.0000000Z` | `Get-Item` |
| **PE Format / Arch** | **PE32 (32-bit x86)**, Machine `0x014c` (`IMAGE_FILE_MACHINE_I386`), GUI Subsystem (`2`) | PE Header + REA |
| **PE COFF Timestamp** | `0x4B1AE3CC` (`2009-12-05T22:50:52+00:00`) | PE COFF Header |
| **Authenticode Signature** | **None / Unsigned** (`Status: NotSigned`, `IMAGE_DIRECTORY_ENTRY_SECURITY` absent) | `Get-AuthenticodeSignature` + `inspect_pe_certificates` |
| **Digital Publisher** | **Unknown / Absent** (no certificate table) | `inspect_pe_certificates` |
| **Embedded `VERSIONINFO`** | **Absent** (`RT_VERSION` type `16` missing; `FileVersionInfo` fields all blank / `0.0.0.0`) | `FileVersionInfo` + `inspect_pe_resources` |
| **PE Stub Size vs. Overlay** | PE ends at `36,864` bytes (`0x9000`); **Overlay = `497,657,274` bytes** | PE Section Table |
| **Imphash (`pefile`)** | `7fa974366048f9c551ef45714595665e` (8 DLLs, 155 standard Win32 imports) | `inspect_pe_imports` |
| **File-wide Byte Entropy** | `7.9982` bits/byte (7,595 64 KiB blocks; high-entropy compressed overlay) | `inspect_byte_entropy` |

### 1.2 Installer Technology & Stub Identification
From `inspect_pe_resources` (specifically `RT_MANIFEST` at offset `35,848`, 958 bytes) and read-only inspection of the 36 KiB PE stub and overlay header:
- **Installer Framework:** **Nullsoft Scriptable Install System (NSIS) v2.46** (`Nullsoft.NSIS.exehead`, `<description>Nullsoft Install System v2.46</description>`).
- **Execution Level Requested:** `requireAdministrator` (`uiAccess="false"`).
- **PE Sections:** `.text` (`0x5e00`), `.rdata` (`0x1400`), `.data` (`0x0400`), `.ndata` (`0xc000` virtual, 0 raw — classic NSIS uninitialized data section), `.rsrc` (`0x1600`).
- **Overlay Signature (offset `0x9000`):** `00 00 00 00 ef be ad de 4e 75 6c 6c 73 6f 66 74 49 6e 73 74` (`0xDEADBEEF` + `"NullsoftInst"`).
- **COFF Timestamp Note:** The `2009-12-05` PE timestamp is the compile time of the standard prebuilt NSIS v2.46 `exehead` stub (released December 2009), **not** the build date of the packaged application inside the overlay.

### 1.3 Does `Setup.exe` Associate with Gaussian 16?
- **Component Role:** Definitely a self-extracting **Windows NSIS installer**, not an actual Gaussian executable (`g16.exe` / `l*.exe`).
- **Product & Revision Association:** **UNDETERMINABLE** without authorized extraction or execution. Because NSIS compresses the installer script header and payload inside the `NullsoftInst` overlay, and there is no Authenticode certificate or `VERSIONINFO` resource, no product name or version string appears in the unencrypted PE stub.
- **Forensic Date Correlation Warning:** Notice that **both** `Setup.exe` and `rel_notes_g09_d01.pdf` share the **exact same `LastWriteTimeUtc` to the second (`2016-12-04T10:03:28.0000000Z`)**. Furthermore, official Gaussian 16 Rev. A.03 documentation/citation dates are late 2016 / early 2017, while Gaussian 09 Rev. D.01 (2013) and E.01 (2015) were distributed prior to G16. Therefore, it is **plausible** (though unproven!) that `Setup.exe` could be a Gaussian 09 installer (e.g., G09W Rev. D.01 or E.01) or an early G16 installer—or an unrelated NSIS installer. **Do not assume it is Gaussian 16.**

---

## 2. Supplied PDF: `D:\Projects\Gaussian16-OSS\rel_notes_g09_d01.pdf`

### 2.1 File & Document Identity
| Property | Observed Value | Evidence |
|---|---|---|
| **File Size / SHA-256** | `326,536` bytes; SHA-256 `B17E460566C0F4DD8E89CF4EF21DCE72E57E3B44DAF45ED970DCDB0B391076A9` | `Get-Item` + `Get-FileHash` |
| **Actual Document Title** | **Gaussian 09 Revision D.01 Release Notes** | Direct PDF read (Page 1) |
| **Publication Date** | **29 April 2013** (`G09 Rev. D.01 Release Notes [4/29/2013]`) | Direct PDF read (Page 1 footer & header) |
| **Software Version & Revision** | **Gaussian 09, Revision D.01** (also summarizes Rev C, Rev B, Rev A, and G09 vs. G03 changes across 12 pages) | Direct PDF read (Pages 1–12) |
| **Is it Gaussian 16?** | **NO.** Confirmed to be **Gaussian 09** documentation. | Direct PDF read |

### 2.2 Scope of Features Documented in `rel_notes_g09_d01.pdf` (Historical Reference)
Key highlights verified from the 12-page PDF:
- **Rev D.01 features (2013):** Separate `Polar=Raman` / `Polar=ROA` from checkpoint force constants; `TDA` (Tamm-Dancoff approximation) for TD-DFT; excitation energy windowing (`GOccSt`, `GOccEnd`, `GDEMin`, `DEMin`, `IFact`, `WhenReduce`); dispersion models (`EmpiricalDispersion=PFD`, `GD3`, `GD3BJ`); functionals (`APFD`, `APF`, `B97D3`, `B2PLYPD3`, `HISSbPBE`, `SOGGA11`, `M11`, `M11L`, `MN12L`, `N12`, `N12SX`, `MN12SX`); Truhlar "calendar" diffuse basis sets (`Jul`, `Jun`, `May`, `Apr`, `TJul`, `TJun`); `SCF=Big`, `SCF=YQC`, `SCF=Restart`; `Int=SuperFineGrid` `(150,974)/(225,974)`; CM5 charges (`Pop=CM5`); NBO 6 external interface; generalized `External` keyword (`InUnf`, `2ElIntegrals`, `IOFchk`); `IRC=GradientOnly` defaulting to `EulerPC`; scratch extension `.scr` → `.skr`; `L=13` angular momentum support.
- **Historical context (Rev C / B / A / G03 diffs):** `Windows64` version introduced in G09 Rev C; `%OldChk` Link 0 directive; `Opt=GEDIIS` replacing `Opt=GDIIS` as default; `SCRF=SMD` solvation; default SCF convergence `10^-8` on density; 2006 CODATA constants.

### 2.3 Classification Decision
In accordance with project rules, `rel_notes_g09_d01.pdf` is formally classified as **historical Gaussian 09 reference material only**. All Gaussian 16 capability targets are sourced from official Gaussian 16 documentation (`gaussian.com`).

---

## 3. Assumptions & Unresolved Questions

- **Unresolved:** Exact product and revision inside `Setup.exe` (requires user licensing verification and explicit approval to inspect/extract in an isolated environment, or replacement with user's documented G16 license).
- **Unresolved:** Why `Setup.exe` is an unsigned 32-bit NSIS v2.46 wrapper (`Nullsoft.NSIS.exehead`, 474.6 MiB) when Gaussian 09 Rev C/D also had 64-bit Windows installers (official Gaussian Windows installers historically shipped via InstallShield/custom setups or NSIS depending on site/distribution—this must not be assumed authentic without publisher verification!).
