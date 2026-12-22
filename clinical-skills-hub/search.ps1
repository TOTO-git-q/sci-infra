# Search the skill index by keyword. Matches against skill name + description.
#
#   powershell -File "<SCI_INFRA_ROOT>\clinical-skills-hub\search.ps1" "sample size"
#   powershell -File "...\search.ps1" "survival|kaplan" -Full
#
# Query is a regex, case-insensitive. -Full prints the untruncated description.
# Keep this file pure ASCII: PS 5.1 reads BOM-less .ps1 as ANSI.

param(
    [Parameter(Mandatory = $true, Position = 0)][string]$Query,
    [switch]$Full,
    [int]$Limit = 40
)

$root = Split-Path -Parent $MyInvocation.MyCommand.Definition
$tsv  = Join-Path $root 'index\all-skills.tsv'
if (-not (Test-Path $tsv)) {
    Write-Output "Index not found: $tsv"
    Write-Output "Run build-index.ps1 first."
    exit 1
}

$rows = Import-Csv -LiteralPath $tsv -Delimiter "`t" |
        Where-Object { $_.name -match $Query -or $_.description -match $Query }

$n = @($rows).Count
if ($n -eq 0) {
    Write-Output "No match for /$Query/ in $((Import-Csv -LiteralPath $tsv -Delimiter "`t").Count) skills."
    Write-Output "Try a broader regex, or browse index/DICTIONARY.md."
    exit 0
}

Write-Output "$n match(es) for /$Query/"
Write-Output ""

# Name matches are almost always what you want, so float them to the top.
$sorted = $rows | Sort-Object @{e = { if ($_.name -match $Query) { 0 } else { 1 } } }, name

$i = 0
foreach ($r in $sorted) {
    if ($i -ge $Limit) {
        Write-Output "... $($n - $Limit) more. Re-run with -Limit $n to see all."
        break
    }
    $desc = $r.description
    if (-not $Full -and $desc.Length -gt 160) { $desc = $desc.Substring(0, 157) + '...' }
    Write-Output "$($r.name)  [$($r.repo)]"
    Write-Output "  $($r.path)"
    Write-Output "  $desc"
    Write-Output ""
    $i++
}
