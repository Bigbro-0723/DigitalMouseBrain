# Rebuild the published pages, then commit and push to GitHub.
#
#   .\scripts\sync_github.ps1                      # publish only (fast)
#   .\scripts\sync_github.ps1 -Rebuild             # rebuild the 3D pages first
#   .\scripts\sync_github.ps1 -Message "..."       # custom commit message
#   .\scripts\sync_github.ps1 -WhatIf              # show what would happen
#
# Only data that is meant to be public is committed: data/raw/ and most of
# data/derived/ stay ignored (see .gitignore and THIRD_PARTY_DATA.md).

[CmdletBinding()]
param(
    [switch]$Rebuild,
    [switch]$SkipPublish,
    [string]$Message,
    [switch]$WhatIf
)

$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
Set-Location $root

function Find-Git {
    $cmd = Get-Command git -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }
    foreach ($p in @("$env:ProgramFiles\Git\cmd\git.exe", "${env:ProgramFiles(x86)}\Git\cmd\git.exe")) {
        if (Test-Path $p) { return $p }
    }
    throw "git not found; install it with: winget install --id Git.Git"
}

$git = Find-Git
Write-Host "repo: $root"

# ---------------------------------------------------------------- build steps
if ($Rebuild) {
    $steps = @(
        @('scripts/build_3d.py', @()),
        @('scripts/build_vessels_3d.py', @('--min-mm3', '1', '--limit', '120', '--budget-vessels', '60000'))
    )
    foreach ($s in $steps) {
        Write-Host "`n==> python $($s[0]) $($s[1] -join ' ')"
        if ($WhatIf) { continue }
        & python (Join-Path $root $s[0]) @($s[1])
        if ($LASTEXITCODE -ne 0) { throw "$($s[0]) failed with exit code $LASTEXITCODE" }
    }
}

if (-not $SkipPublish) {
    Write-Host "`n==> python scripts/publish_web.py"
    if (-not $WhatIf) {
        & python (Join-Path $root 'scripts/publish_web.py')
        if ($LASTEXITCODE -ne 0) { throw "publish_web.py failed with exit code $LASTEXITCODE" }
    }
}

# ---------------------------------------------------------------- git steps
Write-Host "`n==> git add -A"
if (-not $WhatIf) { & $git add -A }

$staged = & $git diff --cached --name-only
if (-not $staged) {
    Write-Host "nothing to commit; checking whether the branch is already in sync"
} else {
    Write-Host "$($staged.Count) file(s) staged:"
    $staged | ForEach-Object { Write-Host "  $_" }
    if (-not $Message) {
        $Message = "Update reference brain pages and data (" + (Get-Date -Format 'yyyy-MM-dd HH:mm') + ")"
    }
    Write-Host "`n==> git commit"
    if (-not $WhatIf) {
        & $git commit -m $Message
        if ($LASTEXITCODE -ne 0) { throw "commit failed with exit code $LASTEXITCODE" }
    }
}

$ahead = & $git rev-list --count 'origin/main..HEAD' 2>$null
if ($null -ne $ahead -and [int]$ahead -eq 0) {
    Write-Host "`nAlready up to date with origin/main - nothing to push."
    exit 0
}

Write-Host "`n==> git push origin main ($ahead commit(s) ahead)"
if (-not $WhatIf) {
    $env:GIT_TERMINAL_PROMPT = '0'      # fail fast instead of hanging on a prompt
    & $git push origin main
    if ($LASTEXITCODE -ne 0) {
        Write-Host @"

Push failed. If it says "could not read Username" the credential helper has no
cached login for GitHub yet. Fix once, in your own terminal (not here):

    git config --global credential.helper manager
    git push origin main        # a browser window opens; sign in once

After that this script works without any prompt.
"@
        exit 1
    }
}

Write-Host "`npushed. Pages: https://bigbro-0723.github.io/DigitalMouseBrain/"
