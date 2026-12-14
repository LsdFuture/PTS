param(
    [Parameter(Mandatory = $true)][string]$Configuration,
    [Parameter(Mandatory = $true)][string]$OutputDirectory,
    [switch]$WithPropertyRuntime
)
$ErrorActionPreference = 'Stop'
$root = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..'))
$build = Join-Path $root 'build\dev-windows-msvc'
$configurationPath = (Resolve-Path -LiteralPath $Configuration).Path
$configRoot = Split-Path -Parent $configurationPath
$config = Get-Content -LiteralPath $configurationPath -Raw -Encoding UTF8 | ConvertFrom-Json
$output = [IO.Path]::GetFullPath($OutputDirectory)
if (Test-Path -LiteralPath $output) {
    throw 'Export directory already exists. Choose a new directory; existing files are never overwritten.'
}
if ($config.schema_version -ne 1) { throw 'Unsupported signal module configuration schema.' }

function Required-File([string]$path) {
    if (-not (Test-Path -LiteralPath $path -PathType Leaf)) { throw "Missing deployment resource: $path" }
    return [IO.Path]::GetFullPath($path)
}
function Config-File([string]$path) {
    if (-not [IO.Path]::IsPathRooted($path)) { $path = Join-Path $configRoot $path }
    return Required-File $path
}
function File-Sha256([string]$path) {
    $algorithm = [Security.Cryptography.SHA256]::Create()
    $stream = [IO.File]::OpenRead($path)
    try { return [BitConverter]::ToString($algorithm.ComputeHash($stream)).Replace('-', '') }
    finally { $stream.Dispose(); $algorithm.Dispose() }
}
$sources = @{}
foreach ($name in @('pts-signal-module.exe', 'amd.dll', 'btf.dll', 'colamd.dll', 'klu.dll', 'suitesparseconfig.dll')) {
    $sources[$name] = Required-File (Join-Path $build $name)
}
$model = Config-File $config.model_package
$solver = Config-File $config.solver
$scenario = Config-File $config.scenario
if ($WithPropertyRuntime) {
    $sources['CoolProp.dll'] = Required-File (Join-Path $root '.tools\coolprop-8.0.0-x64\CoolProp.dll')
    $sources['co2-certified.ptsprop'] = Required-File (Join-Path $root 'runtime\properties\co2-certified.ptsprop')
}
$vswhere = Required-File (Join-Path ${env:ProgramFiles(x86)} 'Microsoft Visual Studio\Installer\vswhere.exe')
$visualStudio = (& $vswhere -latest -products * -version 17 -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath).Trim()
if ([string]::IsNullOrWhiteSpace($visualStudio)) { throw 'Visual Studio runtime locator failed.' }
$crt = $null
foreach ($version in Get-ChildItem -LiteralPath (Join-Path $visualStudio 'VC\Redist\MSVC') -Directory | Sort-Object Name -Descending) {
    $candidate = Join-Path $version.FullName 'x64\Microsoft.VC143.CRT'
    if (Test-Path -LiteralPath $candidate -PathType Container) { $crt = $candidate; break }
}
if ($null -eq $crt) { throw 'Microsoft VC143 x64 redistributable files were not found.' }
foreach ($dll in Get-ChildItem -LiteralPath $crt -Filter '*.dll' -File) { $sources[$dll.Name] = $dll.FullName }
$notices = Required-File (Join-Path $root 'THIRD_PARTY_NOTICES.md')
$protocol = Required-File (Join-Path $root 'docs\signal-module.md')

New-Item -ItemType Directory -Path $output | Out-Null
foreach ($entry in $sources.GetEnumerator()) { Copy-Item -LiteralPath $entry.Value -Destination (Join-Path $output $entry.Key) }
Copy-Item -LiteralPath $model -Destination (Join-Path $output 'model.simpkg')
Copy-Item -LiteralPath $solver -Destination (Join-Path $output 'solver.yaml')
Copy-Item -LiteralPath $scenario -Destination (Join-Path $output 'scenario.yaml')
Copy-Item -LiteralPath $notices -Destination (Join-Path $output 'THIRD_PARTY_NOTICES.md')
Copy-Item -LiteralPath $protocol -Destination (Join-Path $output 'signal-module.md')
$licenses = New-Item -ItemType Directory -Path (Join-Path $output 'licenses')
foreach ($entry in @{
    'PTS.txt' = 'LICENSE'
    'SEUIF97.txt' = 'third_party\SEUIF97-1.2.2\LICENSE'
    'SuiteSparse.txt' = 'third_party\SuiteSparse-7.12.2\LICENSE.txt'
    'LGPL-2.1.txt' = 'third_party\licenses\LGPL-2.1.txt'
    'CLI11.txt' = 'third_party\licenses\CLI11.txt'
    'nlohmann-json.txt' = 'third_party\licenses\nlohmann-json.txt'
    'FlatBuffers.txt' = 'third_party\licenses\FlatBuffers.txt'
}.GetEnumerator()) {
    Copy-Item -LiteralPath (Join-Path $root $entry.Value) -Destination (Join-Path $licenses.FullName $entry.Key)
}
if ($WithPropertyRuntime) {
    Copy-Item -LiteralPath (Join-Path $root 'third_party\licenses\CoolProp-8.0.0.txt') -Destination $licenses.FullName
}
$config.model_package = 'model.simpkg'
$config.solver = 'solver.yaml'
$config.scenario = 'scenario.yaml'
$utf8 = [Text.UTF8Encoding]::new($false)
[IO.File]::WriteAllText((Join-Path $output 'module.json'), ($config | ConvertTo-Json -Depth 100), $utf8)
$launcher = @'
@echo off
setlocal
set "PTS_COOLPROP_DLL="
set "PTS_CO2_PROPERTY_PACKAGE="
if exist "%~dp0CoolProp.dll" set "PTS_COOLPROP_DLL=%~dp0CoolProp.dll"
if exist "%~dp0co2-certified.ptsprop" set "PTS_CO2_PROPERTY_PACKAGE=%~dp0co2-certified.ptsprop"
"%~dp0pts-signal-module.exe" --config "%~dp0module.json"
exit /b %errorlevel%
'@
[IO.File]::WriteAllText((Join-Path $output 'run-module.cmd'), $launcher.Replace("`n", "`r`n"), [Text.Encoding]::ASCII)
$files = @(Get-ChildItem -LiteralPath $output -File -Recurse | Sort-Object FullName | ForEach-Object {
    [ordered]@{ path = $_.FullName.Substring($output.Length+1).Replace('\','/'); bytes = $_.Length; sha256 = (File-Sha256 $_.FullName) }
})
$manifest = [ordered]@{
    schema_version = 1; protocol = 'pts_signal_module_v1'; platform = 'windows-x64'
    property_runtime_included = [bool]$WithPropertyRuntime
    realtime_certification = $false; fluid_or_heat_coupling = $false
    files = $files
}
[IO.File]::WriteAllText((Join-Path $output 'manifest.json'), ($manifest | ConvertTo-Json -Depth 10), $utf8)
Write-Output "Exported standalone signal module: $output"
