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

### Undo Windows Setup

```powershell
# Remove the user environment variable
[Environment]::SetEnvironmentVariable("OPENQC_DFTD3_LIB", $null, "User")

# Remove only the openqc-dftd3 environment (or delete D:\Tools\miniforge3 entirely)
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
