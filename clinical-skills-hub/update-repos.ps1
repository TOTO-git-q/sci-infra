# Pull the latest for every cloned skill repo, re-apply the security removals,
# then rebuild the index.
#   powershell -File "<SCI_INFRA_ROOT>\clinical-skills-hub\update-repos.ps1"
#
# Keep this file pure ASCII: PS 5.1 reads BOM-less .ps1 as ANSI and mangles
# non-ASCII literals.

$root     = Split-Path -Parent $MyInvocation.MyCommand.Definition
$reposDir = Join-Path $root 'repos'
$env:GIT_LFS_SKIP_SMUDGE = '1'   # keep LFS blobs as pointers; saves hundreds of MB

foreach ($repo in (Get-ChildItem $reposDir -Directory | Sort-Object Name)) {
    Write-Output "--- $($repo.Name)"
    $before = git -C $repo.FullName rev-parse --short HEAD
    git -C $repo.FullName fetch --depth 1 origin | Out-Null
    $branch = git -C $repo.FullName rev-parse --abbrev-ref HEAD
    git -C $repo.FullName reset --hard "origin/$branch" | Out-Null
    $after = git -C $repo.FullName rev-parse --short HEAD
    if ($before -eq $after) { Write-Output "    unchanged ($after)" }
    else { Write-Output "    $before -> $after" }
}

# `git reset --hard` above restores anything the security audit removed, so re-apply
# the removals every time. See SECURITY.md for why each path is on the list.
$blocklist = Join-Path $root 'removed-paths.txt'
if (Test-Path $blocklist) {
    Write-Output "`nRe-applying security removals..."
    $n = 0
    foreach ($line in (Get-Content -LiteralPath $blocklist -Encoding UTF8)) {
        $p = $line.Trim()
        if ($p -eq '' -or $p.StartsWith('#')) { continue }
        $full = Join-Path $root ($p -replace '/', '\')
        if (Test-Path -LiteralPath $full) {
            Remove-Item -LiteralPath $full -Recurse -Force -Confirm:$false -ErrorAction SilentlyContinue
            if (Test-Path -LiteralPath $full) { Write-Output "    FAILED to remove: $p" }
            else { Write-Output "    re-removed: $p"; $n++ }
        }
    }
    if ($n -eq 0) { Write-Output "    nothing came back" }
} else {
    Write-Output "`nWARNING: removed-paths.txt is missing - security removals NOT re-applied."
}

Write-Output "`nRebuilding index..."
& (Join-Path $root 'build-index.ps1')
