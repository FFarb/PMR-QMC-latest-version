param(
  [Parameter(Mandatory=$true)][string]$Compiler,
  [string]$SystemName = 'LiH',
  [int]$ThermalizationSteps = 50000,
  [int]$StepsPerSample = 8,
  [switch]$LogUpdateStats
)
$ErrorActionPreference = 'Stop'
$chem = $PSScriptRoot
$work = Join-Path $chem "generated\$SystemName"
$stage = Join-Path $chem 'lih_otoc\src\pmrqmc'
$otoc = Join-Path $chem 'lih_otoc\src\otoc_term'
$exe = Join-Path $chem "lih_otoc\pmr_term_otoc_$SystemName.exe"
$prepareExe = Join-Path $work 'prepare.exe'
$compilerPath = (Resolve-Path -LiteralPath $Compiler).Path
$compilerBin = Split-Path $compilerPath
$env:PATH = $compilerBin + ';' + $env:PATH

& $compilerPath -O2 -std=c++17 (Join-Path $stage 'prepare.cpp') -o $prepareExe
if($LASTEXITCODE -ne 0){ throw 'Could not compile PMR prepare utility.' }
Push-Location $stage
try { & $prepareExe (Join-Path $work 'spin_ham.txt') }
finally { Pop-Location }
if($LASTEXITCODE -ne 0){ throw "Could not generate $SystemName PMR Hamiltonian header." }
Remove-Item -LiteralPath $prepareExe -Force
Copy-Item -LiteralPath (Join-Path $stage 'hamiltonian.hpp') -Destination (Join-Path $work 'hamiltonian.hpp') -Force

$header = Join-Path $stage 'hamiltonian.hpp'
$body = Get-Content -LiteralPath $header -Raw
if($body -notmatch '(?m)^#define PMR_HAS_PROJECTED_ZERO$'){
  Add-Content -LiteralPath $header -Value "`n#define PMR_HAS_PROJECTED_ZERO`n#define PMR_HAS_ORDERED_BLOCKS" -Encoding ascii
}

New-Item -ItemType Directory -Force -Path $otoc | Out-Null
Copy-Item -LiteralPath (Join-Path $chem '..\otoc_native_terms\src\otoc_term\pmr_term_otoc.hpp') -Destination $otoc -Force
Copy-Item -LiteralPath (Join-Path $chem '..\otoc_native_terms\src\pmr_term_otoc_single.cpp') -Destination $otoc -Force
& $compilerPath -std=c++17 -fpermissive -O2 `
  "-DTsteps=$ThermalizationSteps" "-DstepsPerMeasurement=$StepsPerSample" `
  "-DLOG_UPDATE_STATS=$([int]$LogUpdateStats.IsPresent)" `
  -DPARTICLE_NUMBER_TARGET=-1 -DEVEN_SUBLATTICE_TARGET=-1 -DODD_SUBLATTICE_TARGET=-1 `
  -I $stage -I $otoc (Join-Path $otoc 'pmr_term_otoc_single.cpp') -o $exe
if($LASTEXITCODE -ne 0){ throw "Could not compile $SystemName native-term OTOC driver." }
Set-Content -LiteralPath (Join-Path $chem 'lih_otoc\compiler_bin.txt') -Value $compilerBin -Encoding ascii
Write-Output "Built $exe"
