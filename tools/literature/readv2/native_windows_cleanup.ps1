[CmdletBinding()]
param([string]$Publication, [switch]$Execute)
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$primary = 'D:\projects\JLinAlg'
$checkout = Join-Path $primary 'build\fu-1'
$target = Join-Path $checkout 'build\readv2-20261208'
$daemonDir = Join-Path $env:USERPROFILE '.gradle\daemon\9.7.1'
$proof = Join-Path $checkout 'docs\literature\readv2\CLEANUP-WINDOWS.json'
$expectedJar = 'fa0bebba11e11a0a1a820e7078ad7afdbfa350ac6fb1a921ccab3e8e8f8592f3'
$expectedTop = @('feature.gradle','final.log','first.log','gradle-output','LICENSE','project-cache','READ2.py','README.md','transport')
$processLogs = @(
    @{ Id=10932; UUID='5425d757-1f0f-4709-9fc0-4f10213a699c'; Hash='278a85bb4fdda2dcd4f9cb1d1e23fb55d94d7648f76d6de918b43b7c9d19fe98' }
    @{ Id=21988; UUID='a6871313-c28e-4560-8512-21c39f3e03f8'; Hash='d440dd6c1a2a6449dd496b701dfd8bf326abc64be27f304c152cd2c66e0ac478' }
)
function Require-True([bool]$Condition,[string]$Message) { if (-not $Condition) {throw $Message} }
function Get-Digest([string]$File) { (Get-FileHash -LiteralPath $File -Algorithm SHA256).Hash.ToLowerInvariant() }
function Assert-PlainPath([string]$Path) {
    $absolute = [IO.Path]::GetFullPath($Path)
    $cursor = $absolute
    while ($cursor) {
        $entry = Get-Item -LiteralPath $cursor -Force
        Require-True (-not ($entry.Attributes -band [IO.FileAttributes]::ReparsePoint)) "Reparse point at $cursor"
        $parent = [IO.Directory]::GetParent($cursor)
        if ($null -eq $parent) {break}
        $cursor = $parent.FullName
    }
    Require-True ((Resolve-Path -LiteralPath $absolute).ProviderPath -eq $absolute) "Unexpected resolved path $absolute"
}
function Get-PrimaryState {
    $entries = @(git -C $primary -c core.quotepath=false status --porcelain=v1 --untracked-files=all)
    Require-True ($LASTEXITCODE -eq 0 -and $entries.Count -eq 310) 'Protected primary inventory changed'
    $rows = foreach ($e in $entries) {
        $file = Join-Path $primary $e.Substring(3)
        $hash = if (Test-Path -LiteralPath $file -PathType Leaf) { Get-Digest $file } else { '(missing)' }
        $e + [char]9 + $hash
    }
    $utf8 = [Text.Encoding]::UTF8.GetBytes(($rows -join ([char]10)))
    $sha = [Security.Cryptography.SHA256]::Create()
    try {$digest = [BitConverter]::ToString($sha.ComputeHash($utf8)).Replace('-','').ToLowerInvariant()} finally {$sha.Dispose()}
    Require-True ($digest -eq '52ea1704bc48b21274352165c0a795a7d0429119eadbc7114beb36e27b9c7b1d') 'Protected primary content changed'
    $digest
}
Assert-PlainPath $target
Assert-PlainPath $daemonDir
Require-True ($target -eq 'D:\projects\JLinAlg\build\fu-1\build\readv2-20261208') 'Unexpected build root'
$baseFingerprint = Get-PrimaryState
$p181 = Join-Path $checkout 'docs\literature\credible-set-clpp\P181-RESULTS.json'
$protectedP181 = '6d7b1c397186fd971b495979fe3e7a12fe2ea55a51c92b062a13f12b39dc8d4d'
Require-True ((Get-Digest $p181) -eq $protectedP181) 'P181 edit changed'
$worktrees = @(git -C $primary worktree list --porcelain | Where-Object {$_ -like 'worktree *'})
Require-True ($LASTEXITCODE -eq 0 -and $worktrees.Count -eq 7) 'Worktree registrations changed'
foreach ($repo in @($primary,$checkout)) {
    $merge = git -C $repo rev-parse --path-format=absolute --git-path MERGE_HEAD
    Require-True ($LASTEXITCODE -eq 0 -and -not (Test-Path -LiteralPath $merge)) 'Active merge'
}
$tracked = @(git -C $checkout ls-files -- build/readv2-20261208)
Require-True ($LASTEXITCODE -eq 0 -and $tracked.Count -eq 0) 'Build now contains tracked source'
$top = @(Get-ChildItem -LiteralPath $target -Force)
Require-True (-not (Compare-Object $expectedTop @($top.Name))) 'Unexpected top-level build items'
$stack = New-Object 'System.Collections.Generic.Stack[string]'
$stack.Push($target)
$files = 0L; $bytes = 0L
while ($stack.Count) {
    $current = $stack.Pop()
    foreach ($entry in (Get-ChildItem -LiteralPath $current -Force)) {
        Require-True ($entry.FullName.StartsWith($target+'\',[StringComparison]::OrdinalIgnoreCase)) 'Escaped target'
        Require-True (-not ($entry.Attributes -band [IO.FileAttributes]::ReparsePoint)) "Reparse point at $($entry.FullName)"
        Require-True ($entry.Name -ne '.git') 'Nested Git repository or worktree'
        if ($entry.PSIsContainer) {$stack.Push($entry.FullName)} else {$files++; $bytes+=$entry.Length}
    }
}
Require-True ($bytes -eq 837473735 -and $files -eq 16082) 'Generated build file count or bytes changed'
$versions = Get-Content -LiteralPath (Join-Path $checkout 'docs\literature\readv2\BUILD.json') -Raw | ConvertFrom-Json
Require-True ($versions.jar_sha256 -eq $expectedJar -and $versions.tests_passed -eq 12) 'Unexpected publication JAR or test record'
Require-True ((Get-Digest (Join-Path $target 'gradle-output\cli\omicsmatic-0.4.1.jar')) -eq $expectedJar) 'Changed build artifact'
$processes = @(Get-CimInstance Win32_Process)
$active = @($processes | Where-Object {$_.ProcessId -ne $PID -and $_.CommandLine -and $_.CommandLine.IndexOf($target,[StringComparison]::OrdinalIgnoreCase) -ge 0})
Require-True ($active.Count -eq 0) 'A live process still uses the isolated build'
$cacheRoot = Join-Path $env:USERPROFILE '.gradle\.tmp\.cache\expanded\zip_0a4c9070b060336383dbac5c590db29e'
Assert-PlainPath $cacheRoot
Require-True ($cacheRoot -eq 'C:\Users\User\.gradle\.tmp\.cache\expanded\zip_0a4c9070b060336383dbac5c590db29e') 'Unexpected Gradle cache location'
$only = $cacheRoot
foreach ($segment in @('src','ibdseq','IbdScorer.java')) {
    $entries = @(Get-ChildItem -Force -LiteralPath $only)
    Require-True ($entries.Count -eq 1 -and $entries[0].Name -eq $segment) 'Source expansion changed'
    $only = Join-Path $only $segment
    Assert-PlainPath $only
}
Require-True ((Get-Digest $only) -eq '1b523f05270fa9d0a856be8bc792410a008a4c212904a28170f87b7de1b1af9c') 'Expanded scorer differs from committed archive'
$cacheBytes = (Get-Item -LiteralPath $only).Length
Require-True (-not @($processes | Where-Object {$_.Name -like 'java*' -and $_.CommandLine -match 'GradleDaemon|GradleWorkerMain|gradle-wrapper'}).Count) 'Gradle is using shared caches'
$logs = foreach ($rec in $processLogs) {
    $log = Get-Item -LiteralPath (Join-Path $daemonDir ('daemon-'+$rec.Id+'.out.log'))
    Assert-PlainPath $log.FullName
    Require-True ($log.DirectoryName -eq $daemonDir -and (Get-Digest $log.FullName) -eq $rec.Hash) 'A daemon log has changed'
    $text = Get-Content -LiteralPath $log.FullName -Raw
    Require-True ($text.Contains($rec.UUID) -and $text.Contains($checkout) -and $text.Contains('daemon has stopped.')) 'Daemon owner or stopped state mismatch'
    Require-True ($text.Contains('tasks: test --tests org.jlinalg.cli.Readv2*Test')) 'Daemon and build ownership mismatch'
    Require-True (-not @($processes | Where-Object {$_.ProcessId -eq $rec.Id -and $_.Name -like 'java*' -and $_.CommandLine -like '*GradleDaemon*'}).Count) 'Gradle PID is active'
    [pscustomobject]@{path=$log.FullName;bytes=$log.Length;sha256=$rec.Hash;uuid=$rec.UUID}
}
$daemonBytes = ($logs | Measure-Object -Property bytes -Sum).Sum
if (-not $Execute) {
    [pscustomobject]@{status='READY';build=$target;files=$files;build_bytes=$bytes;daemon_bytes=$daemonBytes;stopped_daemons=$logs.Count;protected_primary=310;p181=$protectedP181}|ConvertTo-Json
    return
}
Require-True ($Publication -match '^[0-9a-f]{40}$') 'Pass the verified publication SHA'
Require-True (-not (Test-Path -LiteralPath $proof)) 'A cleanup receipt already exists'
$science = @(git -C $checkout ls-tree -r --name-only $Publication -- docs/literature/readv2/ORIGINAL-COMPARISON.json docs/literature/readv2/BUILD.json)
Require-True ($LASTEXITCODE -eq 0 -and $science.Count -eq 2) 'Missing published release evidence'
$main = @(git -C $checkout ls-remote origin refs/heads/main)
Require-True ($LASTEXITCODE -eq 0 -and $main.Count -eq 1) 'Cannot verify GitHub main'
$mainTip = ($main[0] -split '\s+')[0]
git -C $checkout merge-base --is-ancestor $Publication $mainTip
Require-True ($LASTEXITCODE -eq 0) 'Publication is not reachable from GitHub main'
$dBefore=[IO.DriveInfo]::new('D').AvailableFreeSpace; $cBefore=[IO.DriveInfo]::new('C').AvailableFreeSpace
Remove-Item -LiteralPath $target -Recurse -Force
Remove-Item -LiteralPath $cacheRoot -Recurse -Force
Require-True (-not (Test-Path -LiteralPath $cacheRoot)) 'Source expansion remains'
foreach($log in $logs) {Remove-Item -LiteralPath $log.path -Force}
$dAfter=[IO.DriveInfo]::new('D').AvailableFreeSpace; $cAfter=[IO.DriveInfo]::new('C').AvailableFreeSpace
Require-True (-not (Test-Path -LiteralPath $target)) 'Build still present'
foreach($log in $logs){Require-True (-not (Test-Path -LiteralPath $log.path)) 'Daemon log remains'}
Require-True ((Get-PrimaryState) -eq $baseFingerprint -and (Get-Digest $p181) -eq $protectedP181) 'Preservation verification failed'
[ordered]@{status='PASS';utc=[DateTime]::UtcNow.ToString('o');published_science=$Publication;removed_root=$target;removed_top_level=$expectedTop;removed_files=$files;build_logical_bytes=$bytes;removed_daemon_logs=$logs;daemon_log_bytes=$daemonBytes;removed_gradle_expansion=$cacheRoot;expansion_bytes=$cacheBytes;total_logical_bytes=$bytes+$daemonBytes+$cacheBytes;d_free_bytes_before=$dBefore;d_free_bytes_after=$dAfter;d_free_bytes_change=$dAfter-$dBefore;c_free_bytes_before=$cBefore;c_free_bytes_after=$cAfter;c_free_bytes_change=$cAfter-$cBefore;protected_primary_files=310;primary_fingerprint=$baseFingerprint;neighboring_file_sha256=$protectedP181;worktrees=$worktrees.Count;active_consumers=0;retained='Active worktrees, private scientific data, GCS generations, original Linux runtimes and other builds.';recovery='Rebuild implementation f39ca2eea5507e85703936b5274420d0d3eae1bf using BUILD.json and the committed READ2.py 2.1.1 source. Private scientific data and exact reference generations have separate readback receipts.'}|ConvertTo-Json -Depth 6|Set-Content -LiteralPath $proof -Encoding UTF8
Get-Content -LiteralPath $proof
