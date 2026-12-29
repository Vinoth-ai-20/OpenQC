<#
.SYNOPSIS
    Safely copy new validation reference JSON files from a GitHub Actions zip artifact.
.DESCRIPTION
    Extracts the artifact zip to a temporary folder, locates the `reference` directory
    and `VERSIONS.txt`, copies ONLY `.json` files that do not already exist in
    `validation/reference/` (unless `-Overwrite` is passed), reports new/skipped counts,
    and scans any log/txt files in the archive for `Traceback` or `Error`.
#>
[CmdletBinding()]
param(
    [Parameter(Mandatory = $true)]
    [string]$Zip,

    [switch]$Overwrite
)

$ErrorActionPreference = "Stop"

if (-not (Test-Path -LiteralPath $Zip)) {
    throw "Artifact zip not found: $Zip"
}

$repoRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$destRef = Join-Path $repoRoot "validation\reference"
$destVersions = Join-Path $repoRoot "validation\VERSIONS.txt"

if (-not (Test-Path -LiteralPath $destRef)) {
    New-Item -ItemType Directory -Path $destRef -Force | Out-Null
}

$tempDir = Join-Path ([System.IO.Path]::GetTempPath()) ("openqc_refs_" + [System.Guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory -Path $tempDir -Force | Out-Null

try {
    Write-Host "Extracting $Zip -> $tempDir"
    Expand-Archive -LiteralPath $Zip -DestinationPath $tempDir -Force

    # Scan any log/txt files for errors
    $logFiles = Get-ChildItem -Path $tempDir -Recurse -File -Include *.log,*.txt
    $hits = @()
    foreach ($lf in $logFiles) {
        if ($lf.Name -eq "VERSIONS.txt") { continue }
        $matches = Select-String -Path $lf.FullName -Pattern "Traceback|Error:" -SimpleMatch:$false
        if ($matches) {
            $hits += $matches
        }
    }
    if ($hits.Count -gt 0) {
        Write-Warning "Found $($hits.Count) potential error line(s) in archive logs:"
        $hits | Select-Object -First 20 | ForEach-Object { Write-Warning "  $($_.Filename):$($_.LineNumber): $($_.Line.Trim())" }
    } else {
        Write-Host "Log scan clean (no Traceback/Error found)."
    }

    # Locate reference JSON files
    $refDir = Get-ChildItem -Path $tempDir -Recurse -Directory -Filter "reference" | Select-Object -First 1
    if ($refDir) {
        $srcFiles = Get-ChildItem -Path $refDir.FullName -File
    } else {
        $srcFiles = Get-ChildItem -Path $tempDir -Recurse -File
    }

    $copied = 0
    $skippedExisting = 0
    $skippedNonJson = 0

    foreach ($f in $srcFiles) {
        if ($f.Name -eq "VERSIONS.txt") { continue }
        if ($f.Extension.ToLowerInvariant() -ne ".json") {
            $skippedNonJson++
            continue
        }
        $target = Join-Path $destRef $f.Name
        if ((Test-Path -LiteralPath $target) -and (-not $Overwrite)) {
            $skippedExisting++
            continue
        }
        Copy-Item -LiteralPath $f.FullName -Destination $target -Force
        $copied++
    }

    $versionsSrc = Get-ChildItem -Path $tempDir -Recurse -File -Filter "VERSIONS.txt" | Select-Object -First 1
    if ($versionsSrc) {
        if ((-not (Test-Path -LiteralPath $destVersions)) -or $Overwrite) {
            Copy-Item -LiteralPath $versionsSrc.FullName -Destination $destVersions -Force
            Write-Host "Updated validation/VERSIONS.txt"
        } else {
            Write-Host "Skipped existing validation/VERSIONS.txt (pass -Overwrite to replace)"
        }
    } else {
        Write-Warning "VERSIONS.txt not found in archive."
    }

    Write-Host "Summary: copied=$copied new/updated JSON(s), skipped_existing=$skippedExisting, skipped_non_json=$skippedNonJson"
}
finally {
    if (Test-Path -LiteralPath $tempDir) {
        Remove-Item -LiteralPath $tempDir -Recurse -Force -ErrorAction SilentlyContinue
    }
}
