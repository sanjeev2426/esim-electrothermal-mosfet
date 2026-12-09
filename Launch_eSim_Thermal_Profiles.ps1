[CmdletBinding()]
param([string]$ESimRoot = 'C:\FOSSEE\eSim')
$ErrorActionPreference = 'Stop'
$taskRoot = $PSScriptRoot
$taskPythonGui = Join-Path $ESimRoot 'python\pythonw.exe'
$taskLauncher = Join-Path $taskRoot 'scripts\launch_esim_thermal_profiles.py'
$taskNativeDirectory = Join-Path $taskRoot 'vendor\ngspice47\Spice64\bin'
$taskConsole = Join-Path $taskNativeDirectory 'ngspice_con.exe'
$taskGraphics = Join-Path $taskNativeDirectory 'ngspice.exe'
$taskShare = Join-Path $taskRoot 'vendor\ngspice47\Spice64\share\ngspice'
$taskKicad = Join-Path $ESimRoot 'tools\kicad\bin\kicad-cli.exe'
foreach ($taskPath in @($taskPythonGui,$taskLauncher,$taskConsole,$taskGraphics,$taskKicad)) {
    if (-not (Test-Path -LiteralPath $taskPath -PathType Leaf)) {
        throw "Missing prerequisite: $taskPath"
    }
}
$taskNames = @('ESIM_NGSPICE','ESIM_NGSPICE_GUI','SPICE_LIB_DIR','ESIM_KICAD_CLI','ESIM_ENV_READY','PYTHONDONTWRITEBYTECODE','PATH')
$taskPrevious = @{}
foreach ($taskName in $taskNames) {
    $taskPrevious[$taskName] = [Environment]::GetEnvironmentVariable($taskName,'Process')
}
try {
    $env:ESIM_NGSPICE = $taskConsole
    $env:ESIM_NGSPICE_GUI = $taskGraphics
    $env:SPICE_LIB_DIR = $taskShare
    $env:ESIM_KICAD_CLI = $taskKicad
    $env:ESIM_ENV_READY = '1'
    $env:PYTHONDONTWRITEBYTECODE = '1'
    $env:PATH = (Split-Path -Parent $taskKicad) + [IO.Path]::PathSeparator + $env:PATH
    $taskArguments = @('-B', ('"' + $taskLauncher + '"'), '--esim-root', ('"' + $ESimRoot + '"'))
    Start-Process -FilePath $taskPythonGui -ArgumentList $taskArguments -WorkingDirectory $taskRoot -WindowStyle Hidden
    Write-Output 'eSim started with automatic project thermal profiles and private ngspice 47.'
}
finally {
    foreach ($taskName in $taskNames) {
        [Environment]::SetEnvironmentVariable($taskName,$taskPrevious[$taskName],'Process')
    }
}
