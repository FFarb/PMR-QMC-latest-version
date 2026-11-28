param([Parameter(Mandatory=$true)][string]$Compiler)
$ErrorActionPreference = 'Stop'
$repo = Split-Path $PSScriptRoot
powershell -NoProfile -ExecutionPolicy Bypass -File "$repo\chemistry\build_lih_otoc.ps1" -Compiler $Compiler -SystemName LiH -ThermalizationSteps 50000 -StepsPerSample 8 -LogUpdateStats
if($LASTEXITCODE -ne 0){ throw 'LiH build failed' }
powershell -NoProfile -ExecutionPolicy Bypass -File "$repo\chemistry\run_lih_otoc.ps1" -SystemName LiH -Samples 100000 -Seed 1404 -Beta 5 -TermA 0 -TermB 0 -Output LiH_beta5_D0P0_D0P0.csv
if($LASTEXITCODE -ne 0){ throw 'LiH sample failed' }
