# One-click full reproduction. Windows PowerShell 5.1 compatible ASCII source.
# R 4.4.3; two cohort workers run concurrently. No checkpoint/resume behavior.
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $MyInvocation.MyCommand.Path
$rscript = $env:RSCRIPT_EXE
if ([string]::IsNullOrWhiteSpace($rscript)) {
    $rscript = (Get-Command Rscript -ErrorAction Stop).Source
}
if (-not (Test-Path -LiteralPath $rscript)) { throw "Rscript not found: $rscript" }

# R on this host cannot reliably open non-ASCII paths because of its inherited
# locale. ASCII junctions are created only as runtime entry points; all outputs
# physically remain below the directory containing this script.
$runtimeParent = if ($env:ITGA11_RUNTIME_ROOT) { $env:ITGA11_RUNTIME_ROOT } else { [IO.Path]::GetTempPath() }
$asciiRoot = Join-Path $runtimeParent 'ITGA11_VKO_20260815'
$inputLinkRoot = Join-Path $runtimeParent 'ITGA11_VKO_INPUTS_20260815'
$env:ITGA11_VKO_INPUT_LINK_ROOT = $inputLinkRoot

if (Test-Path -LiteralPath $asciiRoot) {
    $existing = Get-Item -LiteralPath $asciiRoot -Force
    if ($existing.LinkType -ne 'Junction') { throw "Runtime path is not a junction: $asciiRoot" }
    [IO.Directory]::Delete($asciiRoot)
}
New-Item -ItemType Junction -Path $asciiRoot -Target $root | Out-Null

# Resolve frozen inputs by unique ASCII filenames, avoiding non-ASCII literals.
$inputSourceRoot = $env:ITGA11_INPUT_ROOT
if ([string]::IsNullOrWhiteSpace($inputSourceRoot) -or -not (Test-Path -LiteralPath $inputSourceRoot)) {
    throw 'Set ITGA11_INPUT_ROOT to the directory containing the frozen .qs and signature inputs.'
}
$gseSource = Get-ChildItem -LiteralPath $inputSourceRoot -Recurse -File `
    -Filter '03_GSE_network_with_frozen_module_scores_manual_marker.qs' -ErrorAction SilentlyContinue |
    Where-Object { $_.FullName -like '*ITGA11*' } | Select-Object -First 1
$sharedSource = Get-ChildItem -LiteralPath $inputSourceRoot -Recurse -File `
    -Filter '20_Shared34_consensus_genes.tsv' -ErrorAction SilentlyContinue |
    Where-Object { $_.FullName -like '*ITGA11*' -and $_.FullName -like '*hdWGCNA*' } |
    Select-Object -First 1
if ($null -eq $gseSource -or $null -eq $sharedSource) { throw 'Frozen input files could not be resolved.' }
$decoupleTarget = $gseSource.Directory.FullName
$hdwgcnaTarget = $sharedSource.Directory.FullName
$requiredSiblingFiles = @(
    '06_CRA_matrix_with_frozen_hdWGCNA_scores.qs',
    '12_frozen_top50_module_UCell_signatures.tsv',
    'NMF_primary_metaprogram_genes_weights.tsv'
)
foreach ($name in $requiredSiblingFiles) {
    if (-not (Test-Path -LiteralPath (Join-Path $decoupleTarget $name))) {
        throw "Missing frozen sibling input: $name"
    }
}

if (Test-Path -LiteralPath $inputLinkRoot) {
    $inputRootItem = Get-Item -LiteralPath $inputLinkRoot -Force
    if ($inputRootItem.LinkType) { throw "Input link root must be a directory: $inputLinkRoot" }
    Get-ChildItem -LiteralPath $inputLinkRoot -Force | ForEach-Object {
        if ($_.LinkType -ne 'Junction') { throw "Unexpected item in input link root: $($_.FullName)" }
        [IO.Directory]::Delete($_.FullName)
    }
} else {
    New-Item -ItemType Directory -Path $inputLinkRoot | Out-Null
}
New-Item -ItemType Junction -Path (Join-Path $inputLinkRoot 'decouple_inputs') `
    -Target $decoupleTarget | Out-Null
New-Item -ItemType Junction -Path (Join-Path $inputLinkRoot 'hdwgcna_results') `
    -Target $hdwgcnaTarget | Out-Null

function Cleanup-Ascii {
    if (Test-Path -LiteralPath $asciiRoot) { [IO.Directory]::Delete($asciiRoot) }
    if (Test-Path -LiteralPath $inputLinkRoot) {
        Get-ChildItem -LiteralPath $inputLinkRoot -Force | ForEach-Object {
            [IO.Directory]::Delete($_.FullName)
        }
        [IO.Directory]::Delete($inputLinkRoot)
    }
}
# A rerun always starts from scratch and only clears owned subdirectories.
$ownedDirs = @('outputs','objects','figures','qa','logs','temp','derived_inputs')
foreach ($name in $ownedDirs) {
    $path = Join-Path $root $name
    $resolvedRoot = [IO.Path]::GetFullPath($root).TrimEnd('\') + '\'
    $resolvedPath = [IO.Path]::GetFullPath($path)
    if (-not $resolvedPath.StartsWith($resolvedRoot, [StringComparison]::OrdinalIgnoreCase)) {
        throw "Refusing to clear path outside analysis root: $resolvedPath"
    }
    if (Test-Path -LiteralPath $path) { Remove-Item -LiteralPath $path -Recurse -Force }
    New-Item -ItemType Directory -Path $path | Out-Null
}

$code = Join-Path $asciiRoot 'code'
$logs = Join-Path $asciiRoot 'logs'
$prepareScript = Join-Path $code '00_prepare_and_validate_inputs.R'
$prepareProcess = Start-Process -FilePath $rscript -ArgumentList @("`"$prepareScript`"") `
    -RedirectStandardOutput (Join-Path $logs '00_prepare.stdout.log') `
    -RedirectStandardError (Join-Path $logs '00_prepare.stderr.log') `
    -WindowStyle Hidden -PassThru -Wait
if ($prepareProcess.ExitCode -ne 0) { throw 'Input preparation failed.' }

$resolvedSources = @(
    [PSCustomObject]@{ role='decouple_inputs'; source_path=$decoupleTarget },
    [PSCustomObject]@{ role='hdwgcna_results'; source_path=$hdwgcnaTarget }
)
$resolvedSources | Export-Csv -LiteralPath (Join-Path $root 'qa\00_resolved_source_paths.tsv') `
    -Delimiter "`t" -NoTypeInformation -Encoding utf8

$worker = Join-Path $code '01_run_cohort_network_and_KO.R'
$gseOut = Join-Path $logs '01_GSE212966.stdout.log'
$gseErr = Join-Path $logs '01_GSE212966.stderr.log'
$craOut = Join-Path $logs '01_CRA001160.stdout.log'
$craErr = Join-Path $logs '01_CRA001160.stderr.log'

$pGSE = Start-Process -FilePath $rscript -ArgumentList @("`"$worker`"", 'GSE212966') `
    -RedirectStandardOutput $gseOut -RedirectStandardError $gseErr -WindowStyle Hidden -PassThru
$pCRA = Start-Process -FilePath $rscript -ArgumentList @("`"$worker`"", 'CRA001160') `
    -RedirectStandardOutput $craOut -RedirectStandardError $craErr -WindowStyle Hidden -PassThru

$pGSE.WaitForExit()
$pCRA.WaitForExit()
$gseComplete = Test-Path -LiteralPath (Join-Path $root 'outputs\GSE212966\99_COMPLETE.txt')
$craComplete = Test-Path -LiteralPath (Join-Path $root 'outputs\CRA001160\99_COMPLETE.txt')
if (-not $gseComplete -or -not $craComplete) {
    throw "Cohort failure: GSE_complete=$gseComplete, CRA_complete=$craComplete. Inspect logs."
}

$integrateScript = Join-Path $code '02_integrate_and_validate_results.R'
$integrateProcess = Start-Process -FilePath $rscript -ArgumentList @("`"$integrateScript`"") `
    -RedirectStandardOutput (Join-Path $logs '02_integrate.stdout.log') `
    -RedirectStandardError (Join-Path $logs '02_integrate.stderr.log') `
    -WindowStyle Hidden -PassThru -Wait
if ($integrateProcess.ExitCode -ne 0) { throw 'Integration or QA failed.' }

# Remove intermediates; retain formal objects, results, figures, QA, and logs.
$temp = Join-Path $root 'temp'
if (Test-Path -LiteralPath $temp) { Remove-Item -LiteralPath $temp -Recurse -Force }

$txtDir = Join-Path $root 'code_txt'
if (Test-Path -LiteralPath $txtDir) { Remove-Item -LiteralPath $txtDir -Recurse -Force }
New-Item -ItemType Directory -Path $txtDir | Out-Null
Get-ChildItem -LiteralPath $code -Filter '*.R' -File | ForEach-Object {
    Copy-Item -LiteralPath $_.FullName -Destination (Join-Path $txtDir ($_.BaseName + '.txt'))
}
Copy-Item -LiteralPath (Join-Path $root 'run_all.ps1') `
    -Destination (Join-Path $txtDir 'run_all_ps1.txt')

$manifest = Join-Path $root 'qa\99_SHA256_manifest.tsv'
$rows = Get-ChildItem -LiteralPath $root -Recurse -File |
    Where-Object { $_.FullName -ne $manifest } | ForEach-Object {
        $hash = Get-FileHash -LiteralPath $_.FullName -Algorithm SHA256
        [PSCustomObject]@{
            relative_path = $_.FullName.Substring($root.Length + 1)
            bytes = $_.Length
            sha256 = $hash.Hash.ToLowerInvariant()
        }
    }
$rows | Sort-Object relative_path | Export-Csv -LiteralPath $manifest `
    -Delimiter "`t" -NoTypeInformation -Encoding utf8
Set-Content -LiteralPath (Join-Path $root 'RUN_COMPLETE.txt') `
    -Value ("COMPLETE`t" + (Get-Date -Format 'yyyy-MM-dd HH:mm:ss zzz')) -Encoding utf8
Cleanup-Ascii
Write-Output "Complete: $root"
