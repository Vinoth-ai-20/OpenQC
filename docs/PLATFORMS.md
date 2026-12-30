# Supported Platforms

macOS support is **paused until `v1.0.0`** because hosted GitHub macOS runners are unavailable. All existing `cfg(target_os = "macos")` code remains in the repository.

## Platform Matrix

| Platform | Status | Release Binaries | CI Coverage |
|---|---|---|---|
| Windows `x86_64` | Supported | Yes (`openqc-windows-x86_64.zip`) | Full `fmt`/`clippy`/tests/release build |
| Linux `x86_64` | Supported | Yes (`openqc-linux-x86_64.tar.gz`) | Full `fmt`/`clippy`/tests/release build |
| Linux `aarch64` | Source build | No | `cargo check` cross-check on core engine crates |
| macOS (`arm64` / `x86_64`) | Paused until `v1.0.0` (source build best-effort) | No | None (paused) |

Note: An informational Linux-hosted `cargo check --target aarch64-apple-darwin` CI job is skipped because GUI/native dependencies require a macOS SDK.

## Optional `s-dftd3` Empirical Dispersion Library

`s-dftd3` (`LGPL-3.0-or-later`) is loaded dynamically at runtime and never distributed with OpenQC. Search order: `OPENQC_DFTD3_LIB`, executable directory, `CONDA_PREFIX`, then system loader names.

| Platform | Library Filename (conda-forge `simple-dftd3` 1.7.0) | Install |
|---|---|---|
| Linux `x86_64` | `lib/libs-dftd3.so.1` (`libs-dftd3.so.1.7.0`) | `conda install -c conda-forge simple-dftd3` |
| Windows `x86_64` | `Library/bin/libs-dftd3-1.dll` | `conda install -c conda-forge simple-dftd3` |
| macOS (paused) | `lib/libs-dftd3.1.dylib` | `conda install -c conda-forge simple-dftd3` |

Note: Linux CI runs `dispersion-tests` (required) including `openqc dispersion-info --functionals`. Windows CI runs `dispersion-tests-windows` with `continue-on-error: true` while verifying conda-forge DLL runtime dependency resolution in GitHub Actions.

### Windows Setup (Isolated Conda Environment, No Global PATH Change)

```powershell
# 1. Install Miniforge3 (current user only, no PATH edit, no Python registration)
Start-Process .\Miniforge3-Windows-x86_64.exe -ArgumentList "/InstallationType=JustMe","/RegisterPython=0","/AddToPath=0","/S","/D=D:\Tools\miniforge3" -Wait

# 2. Create isolated environment with simple-dftd3 and dftd3-python
D:\Tools\miniforge3\Scripts\conda.exe create -n openqc-dftd3 -c conda-forge simple-dftd3 dftd3-python -y

# 3. Point OpenQC at the DLL (LoadLibraryExW resolves sibling DLLs automatically)
setx OPENQC_DFTD3_LIB "D:\Tools\miniforge3\envs\openqc-dftd3\Library\bin\libs-dftd3-1.dll"

# 4. Verify in a new PowerShell
.\target\release\openqc.exe dispersion-info --functionals
```

Sibling DLLs required by `libs-dftd3-1.dll` (resolved via `LOAD_WITH_ALTERED_SEARCH_PATH`): `libgcc_s_seh-1.dll`, `libgfortran-5.dll`, `libgomp-1.dll`, `libmctc-lib-0.dll`.

### Optional `libxc` and `dftd4` Libraries (`M3`, Same Conda Environment)

`libxc` (`MPL-2.0`) and `dftd4` (`LGPL-3.0-or-later`) are also loaded dynamically at runtime and never bundled or linked. Installed locally into the existing isolated environment (`D:\Tools\miniforge3\envs\openqc-dftd3`, **no global PATH change**):

```powershell
D:\Tools\miniforge3\Scripts\conda.exe install -n openqc-dftd3 -c conda-forge --override-channels libxc-c dftd4 dftd4-python -y
# Installed versions (2026-12-30): libxc-c 7.2.2, dftd4 4.3.1, dftd4-python 4.3.1, multicharge 0.6.0

setx OPENQC_LIBXC_LIB "D:\Tools\miniforge3\envs\openqc-dftd3\Library\bin\xc.dll"
setx OPENQC_DFTD4_LIB "D:\Tools\miniforge3\envs\openqc-dftd3\Library\bin\libdftd4-4.dll"
```

Exact Windows DLLs & siblings in `D:\Tools\miniforge3\envs\openqc-dftd3\Library\bin\`:

- `xc.dll` (`libxc-c 7.2.2`, 51.9 MB; C headers: `xc.h`, `xc_version.h`)
- `libdftd4-4.dll` (`dftd4 4.3.1`, 996 KB; C header: `dftd4.h`; siblings: `libmctc-lib-0.dll`, `libmulticharge-0.dll`, `libjonquil-0.dll`, `libtoml-f-0.dll`, `libgcc_s_seh-1.dll`, `libgfortran-5.dll`, `libgomp-1.dll`, `libquadmath-0.dll`, `libwinpthread-1.dll`)

### Undo Windows Setup

```powershell
# Remove the user environment variables
[Environment]::SetEnvironmentVariable("OPENQC_DFTD3_LIB", $null, "User")
[Environment]::SetEnvironmentVariable("OPENQC_LIBXC_LIB", $null, "User")
[Environment]::SetEnvironmentVariable("OPENQC_DFTD4_LIB", $null, "User")

# Remove only the newly added packages (keeps simple-dftd3)
D:\Tools\miniforge3\Scripts\conda.exe remove -n openqc-dftd3 libxc-c dftd4 dftd4-python -y

# Or remove the entire openqc-dftd3 environment (or delete D:\Tools\miniforge3)
D:\Tools\miniforge3\Scripts\conda.exe env remove -n openqc-dftd3 -y
# Remove-Item -Recurse -Force D:\Tools\miniforge3
```

## Re-enabling macOS (Archived Workflow Snippets)

<details>
<summary>Archived macOS YAML snippets from .github/workflows/ci.yml and .github/workflows/release.yml</summary>

From `.github/workflows/ci.yml`:

```yaml
      matrix:
        os: ${{ github.event_name == 'pull_request' && fromJSON('["ubuntu-latest", "windows-latest"]') || fromJSON('["ubuntu-latest", "windows-latest", "macos-latest"]') }}
```

```yaml
      - if: runner.os != 'macOS'
        run: cargo test --workspace --locked
      - if: runner.os == 'macOS'
        run: cargo test --workspace --lib --locked
```

From `.github/workflows/release.yml`:

```yaml
      matrix:
        os: [ ubuntu-latest, windows-latest, macos-latest ]
```

```yaml
          - os: macos-latest
            target: aarch64-apple-darwin
            artifact_name: openqc-macos-arm64
            ext: ""
          - os: macos-latest
            target: x86_64-apple-darwin
            artifact_name: openqc-macos-x86_64
            ext: ""
```

```markdown
> **Unsigned Binaries:** These release binaries are unsigned (Windows SmartScreen and macOS Gatekeeper may warn on first launch).
```

</details>
