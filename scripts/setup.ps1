# One command to install or upgrade: finds Python 3.11+ and hands everything over to scripts/install.py.
# Examples:
#   powershell -ExecutionPolicy Bypass -File .\scripts\setup.ps1 --models e5 bge --data D:\research --autostart
#   powershell -ExecutionPolicy Bypass -File .\scripts\setup.ps1 --upgrade-from D:\sci-infra-starter
$ErrorActionPreference = 'Stop'
$install = Join-Path (Split-Path -Parent $MyInvocation.MyCommand.Path) 'install.py'
foreach ($cand in @(@('py', '-3.12'), @('py', '-3.11'), @('py', '-3.13'), @('python'))) {
    if (-not (Get-Command $cand[0] -ErrorAction SilentlyContinue)) { continue }
    $exe = $cand[0]
    $pre = @($cand | Select-Object -Skip 1)
    $ErrorActionPreference = 'Continue'
    $ver = & $exe @pre -c 'import sys; print(sys.version_info[0] * 100 + sys.version_info[1])' 2>$null
    $ErrorActionPreference = 'Stop'
    if ($LASTEXITCODE -eq 0 -and [int]$ver -ge 311) {
        & $exe @pre -X utf8 -B $install @args
        exit $LASTEXITCODE
    }
}
Write-Host 'Python 3.11 or newer is needed (3.12 recommended): https://www.python.org/downloads/windows/'
exit 1
