$ErrorActionPreference = 'Stop'

$Rscript = $env:RSCRIPT_EXE
if ([string]::IsNullOrWhiteSpace($Rscript)) {
    $Rscript = (Get-Command Rscript -ErrorAction Stop).Source
}
$ModuleRoot = Split-Path -Parent $MyInvocation.MyCommand.Path

& $Rscript (Join-Path $ModuleRoot 'scripts\01_run_within_state_validation.R') $ModuleRoot
if ($LASTEXITCODE -ne 0) { throw '01_run_within_state_validation.R failed' }

& $Rscript (Join-Path $ModuleRoot 'scripts\02_make_figures.R') $ModuleRoot
if ($LASTEXITCODE -ne 0) { throw '02_make_figures.R failed' }

& $Rscript (Join-Path $ModuleRoot 'scripts\03_validate_outputs.R') $ModuleRoot
if ($LASTEXITCODE -ne 0) { throw '03_validate_outputs.R failed' }

Write-Output "CRA001160 within-state validation completed: $ModuleRoot"
