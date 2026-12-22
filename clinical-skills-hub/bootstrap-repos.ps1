# Shallow-clone the 5 security-audited public medical & scientific skill repos (845 skills),
# apply removed-paths.txt security blocklist, and build the local TSV search index.
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $MyInvocation.MyCommand.Path
$reposDir = Join-Path $root 'repos'
New-Item -ItemType Directory -Force -Path $reposDir | Out-Null
$env:GIT_LFS_SKIP_SMUDGE = '1'

$repos = @(
    @('medsci-skills',                    'https://github.com/Aperivue/medsci-skills.git'),
    @('medical-research-skills',          'https://github.com/aipoch/medical-research-skills.git'),
    @('scientific-agent-skills',          'https://github.com/K-Dense-AI/scientific-agent-skills.git'),
    @('data-analytics-skills',            'https://github.com/nimrodfisher/data-analytics-skills.git'),
    @('claude-statistical-analysis-skill','https://github.com/TerryFYL/claude-statistical-analysis-skill.git')
)

foreach ($item in $repos) {
    $dest = Join-Path $reposDir $item[0]
    if (-not (Test-Path (Join-Path $dest '.git'))) {
        Write-Host "[Clone] $($item[0]) <- $($item[1])" -ForegroundColor Green
        git clone --depth 1 $item[1] $dest
    }
}
& (Join-Path $root 'update-repos.ps1')
