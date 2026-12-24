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

## Re-enabling macOS (Archived Workflow Snippets)

<details>
<summary>Archived macOS YAML snippets from <code>.github/workflows/ci.yml</code> and <code>.github/workflows/release.yml</code></summary>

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
