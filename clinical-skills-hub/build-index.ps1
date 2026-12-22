# Rebuild the skill index. Run after `update-repos.ps1` or any fresh clone.
#   powershell -File "<SCI_INFRA_ROOT>\clinical-skills-hub\build-index.ps1"

$root     = Split-Path -Parent $MyInvocation.MyCommand.Definition
$reposDir = Join-Path $root 'repos'
$indexDir = Join-Path $root 'index'
New-Item -ItemType Directory -Force -Path $indexDir | Out-Null

function Clean-Val([string]$v) {
    if ($null -eq $v) { return '' }
    $v = $v.Trim()
    $v = $v -replace '^[>|][-+]?\s*', ''
    if ($v.Length -ge 2) {
        if (($v[0] -eq '"' -and $v[-1] -eq '"') -or ($v[0] -eq "'" -and $v[-1] -eq "'")) {
            $v = $v.Substring(1, $v.Length - 2)
        }
    }
    return ($v -replace '\s+', ' ').Trim()
}

function Parse-Frontmatter([string]$path) {
    try { $lines = Get-Content -LiteralPath $path -Encoding UTF8 -TotalCount 300 -ErrorAction Stop }
    catch { return $null }
    if (-not $lines -or $lines.Count -eq 0) { return $null }
    # Some repos put a copyright banner in an HTML comment above the frontmatter.
    $start = 0
    while ($start -lt $lines.Count -and $lines[$start].Trim() -eq '') { $start++ }
    if ($start -lt $lines.Count -and $lines[$start].Trim() -match '^<!--') {
        while ($start -lt $lines.Count -and $lines[$start] -notmatch '-->') { $start++ }
        $start++
        while ($start -lt $lines.Count -and $lines[$start].Trim() -eq '') { $start++ }
    }
    if ($start -ge $lines.Count -or $lines[$start].Trim() -ne '---') { return $null }
    $map = @{}
    $key = $null
    for ($i = $start + 1; $i -lt $lines.Count; $i++) {
        $l = $lines[$i]
        if ($l.Trim() -eq '---') { break }
        if ($l -match '^([A-Za-z_][A-Za-z0-9_-]*):\s?(.*)$') {
            $key = $Matches[1].ToLower()
            $map[$key] = $Matches[2]
        } elseif ($key -and $l -match '^\s+\S') {
            $map[$key] = ($map[$key] + ' ' + $l.Trim())
        }
    }
    return $map
}

# For SKILL.md files with no YAML frontmatter: skip HTML comments, front matter
# fences, headings and code fences, and take the first line of real prose.
function Fallback-Desc([string]$path) {
    try { $lines = Get-Content -LiteralPath $path -Encoding UTF8 -TotalCount 200 -ErrorAction Stop }
    catch { return '' }
    $inComment = $false
    $inFence   = $false
    foreach ($l in $lines) {
        $t = $l.Trim()
        if ($inComment) { if ($t -match '-->') { $inComment = $false }; continue }
        if ($t -match '^<!--') { if ($t -notmatch '-->') { $inComment = $true }; continue }
        if ($t -match '^(```|~~~)') { $inFence = -not $inFence; continue }
        if ($inFence) { continue }
        if ($t -eq '' -or $t -eq '---' -or $t -match '^#' -or $t -match '^[-*>|]\s' -or $t -match '^!\[') { continue }
        return (Clean-Val $t)
    }
    return ''
}

$rows = New-Object System.Collections.Generic.List[object]

foreach ($repo in (Get-ChildItem $reposDir -Directory | Sort-Object Name)) {
    $files = Get-ChildItem $repo.FullName -Recurse -Filter 'SKILL.md' -File -ErrorAction SilentlyContinue |
             Where-Object { $_.FullName -notmatch '\\\.git\\' -and $_.FullName -notmatch '\\tests\\fixtures\\' }
    foreach ($f in $files) {
        $fm      = Parse-Frontmatter $f.FullName
        $skillDir = Split-Path -Parent $f.FullName
        $rel      = $skillDir.Substring($repo.FullName.Length).TrimStart('\')
        if ([string]::IsNullOrWhiteSpace($rel)) { $group = '(root)' }
        else {
            $group = Split-Path -Parent $rel
            if ([string]::IsNullOrWhiteSpace($group)) { $group = '(root)' }
        }

        $name = if ($fm -and $fm['name']) { Clean-Val $fm['name'] } else { Split-Path -Leaf $skillDir }
        $desc = if ($fm -and $fm['description']) { Clean-Val $fm['description'] } else { '' }
        if (-not $desc) { $desc = Fallback-Desc $f.FullName }
        if ($desc.Length -gt 400) { $desc = $desc.Substring(0, 397) + '...' }

        $rows.Add([PSCustomObject]@{
            Repo  = $repo.Name
            Group = ($group -replace '\\', '/')
            Name  = $name
            Path  = if ([string]::IsNullOrWhiteSpace($rel)) { 'repos/' + $repo.Name + '/SKILL.md' }
                    else { 'repos/' + $repo.Name + '/' + ($rel -replace '\\', '/') + '/SKILL.md' }
            Desc  = $desc
        })
    }
}

$utf8 = New-Object System.Text.UTF8Encoding($false)

# ---- flat, grep-able table ----------------------------------------------
$tsv = New-Object System.Text.StringBuilder
[void]$tsv.AppendLine("repo`tgroup`tname`tpath`tdescription")
foreach ($r in ($rows | Sort-Object Repo, Group, Name)) {
    [void]$tsv.AppendLine(("{0}`t{1}`t{2}`t{3}`t{4}" -f $r.Repo, $r.Group, $r.Name, $r.Path, $r.Desc))
}
[IO.File]::WriteAllText((Join-Path $indexDir 'all-skills.tsv'), $tsv.ToString(), $utf8)

# ---- one markdown index per repo ----------------------------------------
# Drop per-repo index files whose repo is gone (e.g. removed by the security audit).
$live = @($rows | Select-Object -ExpandProperty Repo -Unique)
Get-ChildItem $indexDir -Filter '*.md' -File |
    Where-Object { $_.BaseName -ne 'DICTIONARY' -and $live -notcontains $_.BaseName } |
    ForEach-Object { Remove-Item -LiteralPath $_.FullName -Force; Write-Output "removed stale index: $($_.Name)" }

foreach ($g in ($rows | Group-Object Repo | Sort-Object Name)) {
    $md = New-Object System.Text.StringBuilder
    [void]$md.AppendLine("# $($g.Name)")
    [void]$md.AppendLine()
    [void]$md.AppendLine("$($g.Count) skills. Paths are relative to the `clinical-skills/` root.")
    [void]$md.AppendLine()
    foreach ($sub in ($g.Group | Group-Object Group | Sort-Object Name)) {
        [void]$md.AppendLine("## $($sub.Name)  _($($sub.Count))_")
        [void]$md.AppendLine()
        foreach ($r in ($sub.Group | Sort-Object Name)) {
            # Keep this file pure ASCII: PS 5.1 reads BOM-less .ps1 as ANSI, which
            # mangles any non-ASCII literal written here.
            [void]$md.AppendLine("- **``$($r.Name)``** -- $($r.Desc)")
            [void]$md.AppendLine("  - ``$($r.Path)``")
        }
        [void]$md.AppendLine()
    }
    [IO.File]::WriteAllText((Join-Path $indexDir "$($g.Name).md"), $md.ToString(), $utf8)
}

# ---- summary for the console --------------------------------------------
$rows | Group-Object Repo | Sort-Object Name |
    Select-Object @{n='Repo';e={$_.Name}}, @{n='Skills';e={$_.Count}} |
    Format-Table -AutoSize
Write-Output "TOTAL: $($rows.Count) skills -> $indexDir"
