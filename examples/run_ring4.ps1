param([Parameter(Mandatory=$true)][string]$Compiler)
$ErrorActionPreference = 'Stop'
$repo = Split-Path $PSScriptRoot
$out = Join-Path $repo 'chemistry\generated\FourSiteRing'
New-Item -ItemType Directory -Force -Path $out | Out-Null
Copy-Item -LiteralPath (Join-Path $repo 'mpi\hamiltonians\heisenberg_ring_4.txt') -Destination (Join-Path $out 'spin_ham.txt') -Force
powershell -NoProfile -ExecutionPolicy Bypass -File "$repo\chemistry\build_lih_otoc.ps1" -Compiler $Compiler -SystemName FourSiteRing -ThermalizationSteps 50000 -StepsPerSample 8 -LogUpdateStats
if($LASTEXITCODE -ne 0){ throw 'Four-site ring build failed' }
powershell -NoProfile -ExecutionPolicy Bypass -File "$repo\chemistry\run_lih_otoc.ps1" -SystemName FourSiteRing -Samples 100000 -Seed 404 -Beta 2 -TermA 0 -TermB 1 -Output ring4_beta2_terms0_1.csv
if($LASTEXITCODE -ne 0){ throw 'Four-site ring sample failed' }
