<#
.SYNOPSIS
Fetch the public input data for G4_PARM_libraries_pipeline (Windows PowerShell).

.DESCRIPTION
The whole workflow reproduces from ONE file: the PARM focused-library (MH4) raw
barcode count table from GEO GSE301246, hg19, ~190 MB. Everything else is
reference annotation, fetched only with -Refs.

  data\raw\GSE301246\GSE301246_PARM_Training_Library_v2_MH4_raw_counts.txt.gz
  data\reference\gencode.v19.annotation.gtf.gz          (-Refs)
  data\reference\hg19_CAGE_peaks_phase1and2.bed.gz      (-Refs)
  external\G4ShapePredictor\                            (-Refs, git clone)

Files whose size already matches data\geo_manifest.tsv are skipped, and partial
downloads are resumed, so re-running after an interruption is safe. A file with
no recorded size cannot be verified -- regenerate the manifest with network
access if you see that warning.

Already have the data somewhere else? Do NOT copy it. Point the workflow at it
with a local overlay:
  Copy-Item config\config.local.example.yaml config\config.local.yaml

This is the PowerShell twin of scripts/01_download_data.sh; keep the two in step.

.EXAMPLE
.\scripts\01_download_data.ps1
.EXAMPLE
.\scripts\01_download_data.ps1 -Refs
.EXAMPLE
.\scripts\01_download_data.ps1 -WhatIf
#>
[CmdletBinding()]
param(
    [switch]$Refs,
    [switch]$WhatIf,
    [string]$Kind
)

$ErrorActionPreference = 'Stop'

$RepoRoot = Split-Path -Parent $PSScriptRoot
$Manifest = Join-Path $RepoRoot 'data\geo_manifest.tsv'
$RawDir   = Join-Path $RepoRoot 'data\raw\GSE301246'
$RefDir   = Join-Path $RepoRoot 'data\reference'
$G4spUrl  = 'https://github.com/donn-liew/G4ShapePredictor'
$G4spDir  = Join-Path $RepoRoot 'external\G4ShapePredictor'

if (-not (Test-Path $Manifest)) {
    Write-Error @"
Manifest not found: $Manifest
Generate it first: Rscript scripts/00_build_manifest.R config/config.yaml
"@
}

$script:Failed = 0

function Get-FileSizeBytes {
    param([string]$Path)
    if (Test-Path $Path) { (Get-Item $Path).Length } else { 0 }
}

# Resumable, size-verified fetch. A recorded size is authoritative: a file that
# exists at exactly that size is complete and is skipped. curl.exe ships with
# Windows 10+ and is used for its --continue-at resume, which
# Invoke-WebRequest cannot do.
function Get-RemoteFile {
    param(
        [string]$Url,
        [string]$Dest,
        [string]$Expected
    )
    $name = Split-Path -Leaf $Dest
    $dir  = Split-Path -Parent $Dest
    if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Force -Path $dir | Out-Null }

    $hasSize = ($Expected -ne 'NA' -and $Expected -and $Expected -ne '0')
    if ($hasSize -and (Test-Path $Dest)) {
        if ((Get-FileSizeBytes $Dest).ToString() -eq $Expected) {
            Write-Host "  [skip] $name (already complete)"
            return
        }
    }
    if ($WhatIf) {
        Write-Host "  [plan] $name"
        Write-Host "         <- $Url"
        return
    }

    Write-Host "  [get ] $name"
    & curl.exe --fail --location --retry 3 --retry-delay 5 --continue-at - `
               --progress-bar --output $Dest $Url
    if ($LASTEXITCODE -ne 0) {
        Write-Warning "download failed: $Url"
        $script:Failed++
        return
    }
    if ($hasSize) {
        $actual = (Get-FileSizeBytes $Dest).ToString()
        if ($actual -ne $Expected) {
            Write-Warning "size mismatch for ${name}: got $actual bytes, expected $Expected"
            $script:Failed++
        }
    } else {
        Write-Warning "no recorded size for $name; completeness not verified."
    }
}

# --- which kinds to fetch --------------------------------------------------
if ($Kind)      { $kinds = @($Kind) }
elseif ($Refs)  { $kinds = @('counts', 'reference') }
else            { $kinds = @('counts') }

# Manifest columns: file url bytes kind library note
$rows = Import-Csv -Path $Manifest -Delimiter "`t"

foreach ($kind in $kinds) {
    $sel = $rows | Where-Object { $_.kind -eq $kind }
    if (-not $sel) {
        Write-Host ''
        Write-Host "${kind}: nothing in the manifest"
        continue
    }
    $mb = 0
    foreach ($r in $sel) { if ($r.bytes -ne 'NA') { $mb += [double]$r.bytes } }
    $mb = [math]::Round($mb / 1MB, 0)
    switch ($kind) {
        'counts'    { $root = $RawDir }
        'reference' { $root = $RefDir }
        default     { $root = $RefDir }
    }
    Write-Host ''
    Write-Host "${kind}: $($sel.Count) file(s), $mb MB  ->  $root"
    # A non-NA `library` becomes a subdirectory, so a multi-file resource (the 23
    # per-chromosome TSS selection BEDs) lands in one place instead of scattering
    # across data\reference\. config\config.yaml refers to that subdirectory by
    # name, so the grouping is part of the contract, not cosmetic.
    foreach ($r in $sel) {
        $destDir = $root
        if ($r.library -and $r.library -ne 'NA' -and $kind -ne 'counts') {
            $destDir = Join-Path $root $r.library
        }
        Get-RemoteFile -Url $r.url -Dest (Join-Path $destDir $r.file) -Expected $r.bytes
    }
}

# --- G4ShapePredictor clone -------------------------------------------------
# Not a download: the model pickles come from the upstream git repository. Kept
# under external\ (git-ignored) and read by the python rules 16, 18a, 18b via
# paths.g4sp_repo. If you already have a clone, point config.local.yaml at it
# instead of cloning again.
if ($Refs -or ($kinds -contains 'reference')) {
    Write-Host ''
    if (Test-Path (Join-Path $G4spDir '.git')) {
        Write-Host "G4ShapePredictor: [skip] already cloned at $G4spDir"
    } elseif ($WhatIf) {
        Write-Host "G4ShapePredictor: [plan] git clone --depth 1 $G4spUrl"
        Write-Host "                         -> $G4spDir"
    } elseif (Get-Command git -ErrorAction SilentlyContinue) {
        Write-Host "G4ShapePredictor: [get ] git clone --depth 1 $G4spUrl"
        $parent = Split-Path -Parent $G4spDir
        if (-not (Test-Path $parent)) { New-Item -ItemType Directory -Force -Path $parent | Out-Null }
        & git clone --depth 1 $G4spUrl $G4spDir
        if ($LASTEXITCODE -ne 0) {
            Write-Warning 'clone failed. The topology rules (16, 18a, 18b) will not run.'
            $script:Failed++
        }
    } else {
        Write-Warning 'git not found; skipping the G4ShapePredictor clone.'
        $script:Failed++
    }
}

Write-Host ''
if ($script:Failed -gt 0) {
    Write-Warning "$($script:Failed) item(s) did not complete. Re-run to resume."
    exit 1
}
if ($WhatIf) {
    Write-Host 'Dry run only; nothing was downloaded.'
} else {
    Write-Host 'Done. Next: snakemake -n'
}
