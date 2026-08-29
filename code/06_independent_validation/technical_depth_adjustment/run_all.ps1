$ErrorActionPreference = "Stop"

$ModuleRoot = Split-Path -Parent $MyInvocation.MyCommand.Path
$Rscript = $env:RSCRIPT_EXE
if ([string]::IsNullOrWhiteSpace($Rscript)) {
    $Rscript = (Get-Command Rscript -ErrorAction Stop).Source
}

if (-not (Test-Path -LiteralPath $Rscript)) {
    throw "Rscript not found: $Rscript"
}

& $Rscript (Join-Path $ModuleRoot "scripts\01_run_technical_adjustment.R") $ModuleRoot
if ($LASTEXITCODE -ne 0) { throw "01_run_technical_adjustment.R failed with exit code $LASTEXITCODE" }
& $Rscript (Join-Path $ModuleRoot "scripts\02_make_figures.R") $ModuleRoot
if ($LASTEXITCODE -ne 0) { throw "02_make_figures.R failed with exit code $LASTEXITCODE" }
& $Rscript (Join-Path $ModuleRoot "scripts\03_validate_outputs.R") $ModuleRoot
if ($LASTEXITCODE -ne 0) { throw "03_validate_outputs.R failed with exit code $LASTEXITCODE" }

Write-Output "CRA001160 technical-depth adjustment completed."
