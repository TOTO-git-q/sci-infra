# medstat R router.  The package-local path is authoritative: an installed
# archive must never silently execute a developer checkout.  No param block is
# used because R's flags (for example -e) must pass through verbatim.

$Tool = $args[0]
$Rest = @()
if ($args.Count -gt 1) { $Rest = $args[1..($args.Count - 1)] }

function ConvertTo-WslPath([string]$p) {
    if ($p -match '^([A-Za-z]):[\\/](.*)$') {
        return '/mnt/' + $Matches[1].ToLower() + '/' + ($Matches[2] -replace '\\', '/')
    }
    return $p
}

function SingleQuote([string]$s) {
    return "'" + ($s -replace "'", "'\\''") + "'"
}

$suite = Split-Path -Parent (Split-Path -Parent $PSCommandPath)
$nativeRoot = if ($env:MEDSTAT_NATIVE_R_ROOT) { $env:MEDSTAT_NATIVE_R_ROOT } else { 'C:\Program Files\R\R-4.6.0\bin' }

if ($env:MEDSTAT_R_NATIVE -eq '1') {
    & (Join-Path $nativeRoot ($Tool + '.exe')) @Rest
    exit $LASTEXITCODE
}

# WSL interop corrupts a script path containing spaces in argv.  Mount the
# package itself at a stable space-free target and translate only that prefix.
$suiteFull = [IO.Path]::GetFullPath($suite).TrimEnd('\\')
function ConvertSuitePath([string]$p) {
    $full = [IO.Path]::GetFullPath($p)
    if ($full.StartsWith($suiteFull, [StringComparison]::OrdinalIgnoreCase)) {
        return '/medstat' + ($full.Substring($suiteFull.Length) -replace '\\', '/')
    }
    return ConvertTo-WslPath $p
}

$cwd = ConvertSuitePath (Get-Location).Path
if ($cwd -notmatch '^/(mnt|medstat)(/|$)') { $cwd = '/tmp' }

$parts = @('exec', 'docker', 'run', '--rm')
foreach ($entry in [Environment]::GetEnvironmentVariables().GetEnumerator()) {
    if ($entry.Key -like 'MEDSTAT_*' -and $entry.Key -notlike 'MEDSTAT_R_*') {
        $parts += @('-e', (SingleQuote ($entry.Key + '=' + $entry.Value)))
    }
}
$suiteWsl = ConvertTo-WslPath $suiteFull
$parts += @('-v', '/mnt/c:/mnt/c', '-v', '/mnt/e:/mnt/e',
    '-v', (SingleQuote ($suiteWsl + ':/medstat')), '-w', (SingleQuote $cwd),
    'medstat-r:latest', (SingleQuote $Tool))
foreach ($a in $Rest) { $parts += (SingleQuote (ConvertSuitePath ([string]$a))) }
$bashCmd = ($parts -join ' ') + "`n"

$scriptName = 'medstat-r-' + $PID + '-' + ([Guid]::NewGuid().ToString('N').Substring(0, 8)) + '.sh'
$scriptWin = Join-Path $env:TEMP $scriptName
$utf8NoBom = New-Object System.Text.UTF8Encoding($false)
[IO.File]::WriteAllText($scriptWin, $bashCmd, $utf8NoBom)
$scriptWsl = ConvertTo-WslPath $scriptWin
try {
    & wsl -e bash $scriptWsl
    $code = $LASTEXITCODE
} finally {
    Remove-Item -LiteralPath $scriptWin -Force -ErrorAction SilentlyContinue
}
exit $code
