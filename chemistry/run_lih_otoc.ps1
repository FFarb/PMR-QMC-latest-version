param(
  [string]$SystemName = 'LiH',
  [int]$Samples = 5000,
  [int]$Seed = 1404,
  [double]$Beta = 0.5,
  [int]$TermA = 0,
  [int]$TermB = 1,
  [string]$Output = 'lih_native_terms_beta0p5.csv'
)
$ErrorActionPreference = 'Stop'
$chem = $PSScriptRoot
$exe = Join-Path $chem "lih_otoc\pmr_term_otoc_$SystemName.exe"
if(-not (Test-Path -LiteralPath $exe)){ throw 'Run build_lih_otoc.ps1 first.' }
$compilerBinFile = Join-Path $chem 'lih_otoc\compiler_bin.txt'
if(Test-Path -LiteralPath $compilerBinFile){
  $compilerBin = (Get-Content -LiteralPath $compilerBinFile -Raw).Trim()
  if(Test-Path -LiteralPath $compilerBin){ $env:PATH = $compilerBin + ';' + $env:PATH }
}
$outDir = Join-Path $chem "generated\$SystemName\otoc"
New-Item -ItemType Directory -Force -Path $outDir | Out-Null
$out = Join-Path $outDir $Output
& $exe $Samples $Seed $Beta $TermA $TermB $out
if($LASTEXITCODE -ne 0){ throw "LiH OTOC returned exit code $LASTEXITCODE" }
Write-Output "Wrote $out"
