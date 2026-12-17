# Independent draw reference for verify.py. Uses .NET's own seeded System.Random.
param([string]$OutputFile)
$ErrorActionPreference='Stop'
$inv=[Globalization.CultureInfo]::InvariantCulture
function New-BalancedOrder([int[]]$Sizes, [Random]$Stream) {
    $groups=[object[]]::new($Sizes.Length)
    $dest=[object[]]::new($Sizes.Length)
    $v=0
    for($j=0;$j -lt $Sizes.Length;$j++){
        $groups[$j]=[int[]]($v..($v+$Sizes[$j]-1))
        $dest[$j]=[Collections.Generic.List[int]]::new()
        $v+=$Sizes[$j]
    }
    $order=[int[]](0..($Sizes.Length-1))
    foreach ($a in $groups + (,$order)) {
        for($j=0;$j -lt $a.Length-1;$j++){
            $t=$Stream.Next($j,$a.Length)
            $a[$j],$a[$t]=$a[$t],$a[$j]
        }
    }
    $j=0
    foreach ($g in $order) {
        foreach ($k in $groups[$g]) {
            while ($dest[$j].Count -ge $Sizes[$j]) { $j=($j+1)%$Sizes.Length }
            $dest[$j].Add($k)
            $j=($j+1)%$Sizes.Length
        }
    }
    return (($dest | ForEach-Object { $_ -join ',' }) -join ',')
}
$w=[IO.StreamWriter]::new($OutputFile,$false,[Text.UTF8Encoding]::new($false))
try {
    $stream=[Random]::new(7)
    for($i=0;$i -lt 50000;$i++){
        do {
            $x=2*$stream.NextDouble()-1
            $y=2*$stream.NextDouble()-1
            $u=$x*$x+$y*$y
        } while ($u -eq 0 -or $u -ge 1)
        $a=[Math]::Sqrt(-2*[Math]::Log($u)/$u)
        $w.WriteLine(($y*$a).ToString("R",$inv))
        $w.WriteLine(($x*$a).ToString("R",$inv))
    }
    $stream=[Random]::new(7)
    for($i=0;$i -lt 250;$i++){ $w.WriteLine((New-BalancedOrder @(3,3) $stream)) }
    for($i=0;$i -lt 250;$i++){ $w.WriteLine((New-BalancedOrder @(3,3,3) ([Random]::new($i)))) }
} finally { $w.Dispose() }
