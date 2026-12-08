[CmdletBinding()]
param([string]$Publication, [switch]$Execute)
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$primary = 'D:\projects\JLinAlg'
$checkout = Join-Path $primary 'build\fu-1'
$target = Join-Path $checkout 'build\tissue-20261208'
$daemonDir = Join-Path $env:USERPROFILE '.gradle\daemon\9.7.1'
$proof = Join-Path $checkout 'docs\literature\tissue\CLEANUP-WINDOWS.json'
$expectedJar = '32218e126ca25d8450dfcf124185afd4a0df2fd4cabc6001563ed8363433618c'
$expectedTop = @('corrected.log','feature.gradle','final.log','gradle-output','pilot.log','project-cache','qualified.log','source')
$processLogs = @(
    @{ Id=102012; Role='pilot'; UUID='cea7c17a-ef53-4bdb-8788-6025593930e3'; Hash='b860f8254662fb9ff16e8852f7c2a35c165dff21b279de9369acd87251a961a9' }
    @{ Id=114620; Role='final'; UUID='b29ad2b7-8f25-45cf-963f-f8265f6ee53e'; Hash='c4c9d609c5009587bcb6e916e02be78cdfc89e183a900ffffbeade9dd921abf1' }
    @{ Id=50040; Role='corrected'; UUID='db4680ed-233e-4f72-8198-ce5afae9e3e3'; Hash='2a351b45e8628323af3f1aa96ad4947fc92352df31701a8da587db056d61b42b' }
    @{ Id=46836; Role='qualified'; UUID='c2007935-df7f-4ef8-9881-5befae142fc6'; Hash='47a9c49857e459b0d312f89a64731e5bf89bee5768c6aee560b861dc40b84477' }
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
Require-True ($target -eq 'D:\projects\JLinAlg\build\fu-1\build\tissue-20261208') 'Unexpected build root'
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
$tracked = @(git -C $checkout ls-files -- build/tissue-20261208)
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
Require-True ($bytes -eq 770374348 -and $files -eq 15859) 'Generated build file count or bytes changed'
$versions = Get-Content -LiteralPath (Join-Path $checkout 'docs\literature\tissue\BUILD.json') -Raw | ConvertFrom-Json
Require-True ($versions.jar_sha256 -eq $expectedJar -and $versions.tests_passed -eq 30) 'Unexpected publication JAR or test record'
Require-True ((Get-Digest (Join-Path $target 'gradle-output\cli\omicsmatic-0.4.1.jar')) -eq $expectedJar) 'Changed build artifact'
$sourceHashes = ConvertFrom-Json '{"downstream.py":"675a835d8c3be7b814a9e0557358476ff296a4600647eb1b2cd06989b6b3e597","experiments.py":"994440ff5bb32d2f098fc08972514001e5e56bd4ec077bc8ea284a3b15ed0a10","LICENSE":"33d054478cf78396a8e9f5e5a32b6390dfb36dd4318865e8301edd450cc5473f","main.py":"b922c6f2421fe9b4b76a99b37d15e9639bd6f851ecb8858927062c079bc73a5a","p009_build_calibration_scores.txt":"df5b6acce501ac8251d23bb37a020cfdd25b6a9ced48175edc2f78ca16bb4bd5","p009_cell_centered_variability.txt":"ed67f3f469dd56007ebeaea2d4bed86948fe7fc01a4cc9edb6918477e69f06bd","p009_conformalize_prediction_interval.txt":"1c051fa7a58b1335299799e58fc75501bd89365aa86f818d3fb8548ed02bf4fc","p009_downstream.py":"c21aab6326bb4cd4c1d510625448bd83b714d05fffcd5e53883a75cbc69a5d6c","p009_get_best_k.txt":"82b7029e42dde64f6d89fedc564b184d69f897cb6302577c0407ae506c50de99","p009_get_grouping.txt":"2d1e619ba5c0a8397c5b318cbbdb290fc2fe546189ce76a985ce138b80558507","p009_get_spatial_uncertainty_scores.txt":"b75a42a5e00b5184dbb8c8add32a5d5c75ac10bb6e668b3727e239b8bc72e2cd","p009_main.py":"2f19c70397c61db5f971613fd0cb70af6c3b14bfd0fc40e605fd20d777c19be8","release_main.py":"6ef87e6c7da45be13317839deb6e7565046b8a406c480d66118e10d5fb121322","_binary_tree.pxi":"41e8b66f3c3cb03be7f40764715385cd841eca63e69e88a18b550cb2ee111b24","_heap.pyx":"f754a61eb02ed6f0a43a9de8d71382023479d7826971162ad4c882831b14d984","_kd_tree.pyx":"0aba131375c7469e5c80e1491cefe7d17acf2c4fc7514ca688ee4e22f1179f2e","_partition_nodes.pyx":"f0e6fcb71384f3a7c21eccf8141835865280ee59b6cb89430e5c06b0ca3e9ca5","_sorting.pyx":"b8a5c9a7a4439a058b0c698bdb27e6868ba62a153fa700504099039b528d54e8"}'
$sourceEntries = @($sourceHashes.psobject.Properties)
Require-True (@(Get-ChildItem -LiteralPath (Join-Path $target 'source') -Force).Count -eq $sourceEntries.Count) 'Snapshot inventory differs'
foreach ($s in $sourceEntries) {
    Require-True ((Get-Digest (Join-Path $target ('source\'+$s.Name))) -eq $s.Value) "Changed source snapshot $($s.Name)"
}
$processes = @(Get-CimInstance Win32_Process)
$active = @($processes | Where-Object {$_.ProcessId -ne $PID -and $_.CommandLine -and $_.CommandLine.IndexOf($target,[StringComparison]::OrdinalIgnoreCase) -ge 0})
Require-True ($active.Count -eq 0) 'A live process still uses the isolated build'
$logs = foreach ($rec in $processLogs) {
    $log = Get-Item -LiteralPath (Join-Path $daemonDir ('daemon-'+$rec.Id+'.out.log'))
    Assert-PlainPath $log.FullName
    Require-True ($log.DirectoryName -eq $daemonDir -and (Get-Digest $log.FullName) -eq $rec.Hash) 'A daemon log has changed'
    $text = Get-Content -LiteralPath $log.FullName -Raw
    Require-True ($text.Contains($rec.UUID) -and $text.Contains($checkout) -and $text.Contains('daemon has stopped.')) 'Daemon owner or stopped state mismatch'
    $run = Get-Item -LiteralPath (Join-Path $target ($rec.Role+'.log'))
    Require-True (([Math]::Abs(($run.LastWriteTimeUtc-$log.LastWriteTimeUtc).TotalSeconds) -lt 2) -and (Select-String -LiteralPath $run.FullName -Pattern 'BUILD SUCCESSFUL' -Quiet)) 'Daemon and build times do not match'
    Require-True (-not @($processes | Where-Object {$_.ProcessId -eq $rec.Id -and $_.Name -like 'java*'}).Count) 'Gradle PID is active'
    [pscustomobject]@{path=$log.FullName;bytes=$log.Length;sha256=$rec.Hash;uuid=$rec.UUID;build=$rec.Role}
}
$daemonBytes = ($logs | Measure-Object -Property bytes -Sum).Sum
if (-not $Execute) {
    [pscustomobject]@{status='READY';build=$target;files=$files;build_bytes=$bytes;daemon_bytes=$daemonBytes;stopped_daemons=$logs.Count;protected_primary=310;p181=$protectedP181}|ConvertTo-Json
    return
}
Require-True ($Publication -match '^[0-9a-f]{40}$') 'Pass the verified publication SHA'
Require-True (-not (Test-Path -LiteralPath $proof)) 'A cleanup receipt already exists'
$science = @(git -C $checkout ls-tree -r --name-only $Publication -- docs/literature/tissue/ORIGINAL-COMPARISON.json docs/literature/tissue/BUILD.json)
Require-True ($LASTEXITCODE -eq 0 -and $science.Count -eq 2) 'Missing published release evidence'
$main = @(git -C $checkout ls-remote origin refs/heads/main)
Require-True ($LASTEXITCODE -eq 0 -and $main.Count -eq 1) 'Cannot verify GitHub main'
$mainTip = ($main[0] -split '\s+')[0]
git -C $checkout merge-base --is-ancestor $Publication $mainTip
Require-True ($LASTEXITCODE -eq 0) 'Publication is not reachable from GitHub main'
$dBefore=[IO.DriveInfo]::new('D').AvailableFreeSpace; $cBefore=[IO.DriveInfo]::new('C').AvailableFreeSpace
Remove-Item -LiteralPath $target -Recurse -Force
foreach($log in $logs) {Remove-Item -LiteralPath $log.path -Force}
$dAfter=[IO.DriveInfo]::new('D').AvailableFreeSpace; $cAfter=[IO.DriveInfo]::new('C').AvailableFreeSpace
Require-True (-not (Test-Path -LiteralPath $target)) 'Build still present'
foreach($log in $logs){Require-True (-not (Test-Path -LiteralPath $log.path)) 'Daemon log remains'}
Require-True ((Get-PrimaryState) -eq $baseFingerprint -and (Get-Digest $p181) -eq $protectedP181) 'Preservation verification failed'
[ordered]@{status='PASS';utc=[DateTime]::UtcNow.ToString('o');published_science=$Publication;removed_root=$target;removed_top_level=$expectedTop;removed_files=$files;build_logical_bytes=$bytes;removed_daemon_logs=$logs;daemon_log_bytes=$daemonBytes;total_logical_bytes=$bytes+$daemonBytes;d_free_bytes_before=$dBefore;d_free_bytes_after=$dAfter;d_free_bytes_change=$dAfter-$dBefore;c_free_bytes_before=$cBefore;c_free_bytes_after=$cAfter;c_free_bytes_change=$cAfter-$cBefore;protected_primary_files=310;primary_fingerprint=$baseFingerprint;neighboring_file_sha256=$protectedP181;worktrees=$worktrees.Count;active_consumers=0;retained='Active worktrees, private scientific data, GCS generations, original Linux runtimes and other builds.';recovery='Build implementation 50e668772c63482ae0bda83983b56af9bbdd0064 using BUILD.json; source snapshots derive from pinned TISSUE and scikit-learn 1.1.3.'}|ConvertTo-Json -Depth 6|Set-Content -LiteralPath $proof -Encoding UTF8
Get-Content -LiteralPath $proof
