param([Parameter(Mandatory=$true)][string]$Compiler)
$ErrorActionPreference = 'Stop'
$repo = Split-Path $PSScriptRoot
$py = if($env:PYTHON_EXE){$env:PYTHON_EXE}else{'python'}
$out = Join-Path $repo 'chemistry\generated\Be'
New-Item -ItemType Directory -Force -Path $out | Out-Null
Push-Location $out
try {
  & $py ..\..\pipeline\of_build_molecule.py --config ..\..\pipeline\molecule_Be.yaml --force
  if($LASTEXITCODE -ne 0){ throw 'Be Psi4 generation failed' }
  & $py ..\..\pipeline\export_fermion_ham.py --metadata metadata.json --out fermion_ham.txt
  if($LASTEXITCODE -ne 0){ throw 'Be fermion export failed' }
  & $py ..\..\pipeline\make_spin_ham.py --fermion fermion_ham.txt --out spin_ham.txt --sha spin_ham.sha256
  if($LASTEXITCODE -ne 0){ throw 'Be Jordan-Wigner mapping failed' }
} finally { Pop-Location }
powershell -NoProfile -ExecutionPolicy Bypass -File "$repo\chemistry\build_lih_otoc.ps1" -Compiler $Compiler -SystemName Be -ThermalizationSteps 50000 -StepsPerSample 8 -LogUpdateStats
if($LASTEXITCODE -ne 0){ throw 'Be build failed' }
powershell -NoProfile -ExecutionPolicy Bypass -File "$repo\chemistry\run_lih_otoc.ps1" -SystemName Be -Samples 100000 -Seed 413 -Beta 5 -TermA 0 -TermB 0 -Output Be_beta5_D0P0_D0P0.csv
if($LASTEXITCODE -ne 0){ throw 'Be sample failed' }
