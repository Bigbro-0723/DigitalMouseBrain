<#
.SYNOPSIS
  Publish this repository to GitHub and print the GitHub Pages setup steps.

.DESCRIPTION
  Does the mechanical part of publishing:
    1. makes sure git is on PATH,
    2. renames the current branch to `main` if needed,
    3. sets (or replaces) the `origin` remote,
    4. pushes, then tells you how to switch on GitHub Pages.

  It never stores credentials: authentication goes through Git Credential Manager,
  which opens a browser window on the first push. Run it in a normal interactive
  terminal (not inside a tool panel that disables prompts).

.PARAMETER RepoUrl
  Either "owner/repo" or a full URL:
    publish_to_github.ps1 -RepoUrl "wayne/reference-brain"
    publish_to_github.ps1 -RepoUrl "https://github.com/wayne/reference-brain.git"

.PARAMETER DryRun
  Do everything except the actual push.

.EXAMPLE
  powershell -ExecutionPolicy Bypass -File scripts\publish_to_github.ps1 -RepoUrl "wayne/reference-brain"
#>
[CmdletBinding()]
param(
    [string]$RepoUrl,
    [switch]$DryRun
)

# Native commands write progress/fatal messages to stderr. With
# ErrorActionPreference=Stop, PowerShell 5.1 turns those into terminating errors
# before we can inspect $LASTEXITCODE, so keep it at Continue and check the exit
# code explicitly.
$ErrorActionPreference = 'Continue'

function Ok($msg)   { Write-Host "  [OK] $msg" -ForegroundColor Green }
function Info($msg) { Write-Host "  ->   $msg" -ForegroundColor Cyan }
function Warn($msg) { Write-Host "  [!]  $msg" -ForegroundColor Yellow }

function Fail($msg) {
    Write-Host ""
    Write-Host "  [X] $msg" -ForegroundColor Red
    Write-Host ""
    exit 1
}

function Invoke-Git {
    param([Parameter(ValueFromRemainingArguments = $true)][string[]]$Args)
    $out = & git @Args 2>&1 | Out-String
    [pscustomobject]@{ Code = $LASTEXITCODE; Out = $out.Trim() }
}

# ---------------------------------------------------------------- 1. locate git
$gitCmdDir = "C:\Program Files\Git\cmd"
if (-not (Get-Command git -ErrorAction SilentlyContinue)) {
    if (Test-Path (Join-Path $gitCmdDir "git.exe")) {
        $env:Path = "$gitCmdDir;$env:Path"
        Info "git was not on PATH; using $gitCmdDir"
    } else {
        Fail "git not found. Install it first:`n      winget install --id Git.Git -e --source winget"
    }
}
Ok ("git " + (Invoke-Git --version).Out)

# ---------------------------------------------------------------- 2. repo root
$root = Split-Path -Parent $PSScriptRoot
Push-Location $root
if (-not (Test-Path (Join-Path $root ".git"))) {
    Pop-Location
    Fail "$root is not a git repository (no .git directory)."
}
Ok "repository root: $root"

$branch = (Invoke-Git rev-parse --abbrev-ref HEAD).Out
if ($branch -ne 'main') {
    Info "renaming branch '$branch' to 'main'"
    Invoke-Git branch -M main | Out-Null
}
$commits = (Invoke-Git rev-list --count HEAD).Out
if ($commits -eq '0') {
    Pop-Location
    Fail "no commits yet. Run:  git add . ; git commit -m 'initial commit'"
}
Ok "branch: main ($commits commit(s))"

$dirty = (Invoke-Git status --porcelain).Out
if ($dirty) {
    Warn "working tree has uncommitted changes; they will NOT be pushed"
    ($dirty -split "`r?`n" | Select-Object -First 5) | ForEach-Object { Write-Host "        $_" }
}

# ---------------------------------------------------------------- 3. remote URL
if (-not $RepoUrl) {
    Write-Host ""
    Write-Host "  Enter the repository you just created on GitHub," -ForegroundColor Yellow
    Write-Host "  e.g.  myname/reference-brain" -ForegroundColor Yellow
    $RepoUrl = Read-Host "  GitHub repo"
}

$RepoUrl = $RepoUrl.Trim()
if ($RepoUrl -match '^(https?://[^/]+)/([^/]+)/([^/#?]+?)(\.git)?/?$') {
    $webHost = $Matches[1].TrimEnd('/')
    $owner   = $Matches[2]
    $name    = $Matches[3]
} elseif ($RepoUrl -match '^([\w.\-]+)/([\w.\-]+?)(\.git)?/?$') {
    $webHost = 'https://github.com'
    $owner   = $Matches[1]
    $name    = $Matches[2]
} else {
    Pop-Location
    Fail "cannot parse '$RepoUrl'. Use owner/repo or a full https URL."
}
$slug = "$owner/$name"
$url  = "$webHost/$slug.git"
Ok "target: $url"

# ---------------------------------------------------------------- 4. remote
$remotes = (Invoke-Git remote).Out -split "`r?`n"
if ($remotes -contains 'origin') {
    Invoke-Git remote set-url origin $url | Out-Null
    Ok "updated existing 'origin'"
} else {
    Invoke-Git remote add origin $url | Out-Null
    Ok "added 'origin'"
}

# ---------------------------------------------------------------- 5. push
if ($DryRun) {
    Info "DryRun: skipping the push"
} else {
    Info "pushing main -- a browser window may open for GitHub login"
    $push = Invoke-Git push -u origin main
    Write-Host $push.Out
    if ($push.Code -ne 0) {
        Write-Host ""
        Write-Host "  Push failed. Most likely cause:" -ForegroundColor Yellow
        if ($push.Out -match 'Repository not found') {
            Write-Host "    The repository does not exist yet, or the URL is wrong."
            Write-Host "    Create it at https://github.com/new (Public, no README/.gitignore/license),"
            Write-Host "    then run this script again with the correct owner/repo."
        } elseif ($push.Out -match 'rejected|non-fast-forward|fetch first|failed to push some refs') {
            Write-Host "    The remote already has commits (e.g. you ticked 'Add a README' when"
            Write-Host "    creating it). Either delete and recreate the repo empty, or run:"
            Write-Host "        git pull --rebase origin main"
            Write-Host "        git push -u origin main"
        } elseif ($push.Out -match 'Authentication failed|could not read Username|terminal prompts disabled|askpass') {
            Write-Host "    Git could not ask you for credentials in this terminal."
            Write-Host "    Run from a normal PowerShell window so Git Credential Manager can"
            Write-Host "    open the browser login."
        } elseif ($push.Out -match 'Could not resolve host|Failed to connect|timed out') {
            Write-Host "    Network problem reaching GitHub. Check connection/proxy, then retry."
        } else {
            Write-Host "    Re-run the same command to retry; nothing local was changed."
        }
        Pop-Location
        exit 1
    }
    Ok "pushed: $webHost/$slug"
}

# ---------------------------------------------------------------- 6. next steps
if ($webHost -match 'github\.com') {
    $pagesUrl = "https://$($owner.ToLower()).github.io/$($name.ToLower())/"
} else {
    $pagesUrl = "<your pages url>"
}

Write-Host ""
Write-Host "  ============================================================" -ForegroundColor White
Write-Host "   Remaining step: turn on GitHub Pages (~1 minute)"          -ForegroundColor White
Write-Host "  ============================================================" -ForegroundColor White
Write-Host "   1. open   $webHost/$slug/settings/pages"
Write-Host "   2. Source : Deploy from a branch"
Write-Host "   3. Branch : main"
Write-Host "   4. Folder : /docs       <-- important, GitHub only offers / and /docs"
Write-Host "   5. Save, wait ~1 min, then open:"
Write-Host "        $pagesUrl" -ForegroundColor Yellow
Write-Host ""
Write-Host "  docs/index.html is a self-contained single file, so it behaves the"
Write-Host "  same offline (double-click web\index.html) and on Pages."
Write-Host ""

Pop-Location
