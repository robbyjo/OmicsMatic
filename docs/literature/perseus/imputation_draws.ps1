# SPDX-License-Identifier: GPL-3.0-or-later
# Independent .NET reference for repeated DIA imputation. Use a fresh stream for each seed.
param([string]$OutputFile, [string]$Seeds, [string]$Count)
$ErrorActionPreference = 'Stop'
$inv = [Globalization.CultureInfo]::InvariantCulture
if ($args.Count -ne 0 -or [string]::IsNullOrWhiteSpace($OutputFile)) {
    throw 'Supply a new output file, a comma-separated seed list and a draw count.'
}
[int]$n = 0
if ($Count -notmatch '\A[0-9]+\z' -or
    ![int]::TryParse($Count, [Globalization.NumberStyles]::None, $inv, [ref]$n) -or
    $n -lt 1 -or $n -gt 1000000) {
    throw 'Count must be an integer from 1 through 1000000.'
}
$validated = [Collections.Generic.List[int]]::new()
foreach ($token in $Seeds.Split(',')) {
    [int]$seed = 0
    if ($token -notmatch '\A[+-]?[0-9]+\z' -or
        ![int]::TryParse($token, [Globalization.NumberStyles]::AllowLeadingSign, $inv, [ref]$seed)) {
        throw 'Use comma-separated signed 32-bit integers for Seeds.'
    }
    $validated.Add($seed)
}

$file = [IO.File]::Open($OutputFile, [IO.FileMode]::CreateNew, [IO.FileAccess]::Write)
try {
    $writer = [IO.StreamWriter]::new($file, [Text.UTF8Encoding]::new($false))
    try {
        $writer.NewLine = "`n"
        $writer.WriteLine("seed`tindex`tvalue")
        foreach ($seed in $validated) {
            $stream = [Random]::new($seed)
            $prefix = $seed.ToString($inv) + "`t"
            for ($i = 1; $i -le $n; $i += 2) {
                do {
                    $x = 2 * $stream.NextDouble() - 1
                    $y = 2 * $stream.NextDouble() - 1
                    $u = $x*$x + $y*$y
                } while ($u -eq 0 -or $u -ge 1)
                $a = [Math]::Sqrt(-2 * [Math]::Log($u) / $u)
                # Match draws.ps1: y first, then x unless the final draw count is odd.
                $writer.WriteLine($prefix + $i.ToString($inv) + "`t" + ($y*$a).ToString('R', $inv))
                if ($i -lt $n) {
                    $writer.WriteLine($prefix + ($i+1).ToString($inv) + "`t" + ($x*$a).ToString('R', $inv))
                }
            }
        }
    } finally { $writer.Dispose() }
} finally { $file.Dispose() }
