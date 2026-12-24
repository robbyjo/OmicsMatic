"""Check the numerical routines from the pinned Ensembl release 116 plugin, without a VEP installation."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from verify import allele_windows, enumerate_windows, table, digest

PLUGIN_SHA = "24f0f7cc2fd122981adf5cd346ee6a4d3c47f532c4071e9fce961890e9a4b0b3"
# https://raw.githubusercontent.com/Ensembl/VEP_plugins/release/116/MaxEntScan.pm
HEADER = b"""use strict;
use warnings;
use Digest::MD5 qw(md5_hex);
our $CACHE_SIZE=50;
my $m=bless {_dir=>'.',cache=>{score3=>[],score5=>[]}}, 'main';
$m->{score5_seq}=$m->score5_makesequencematrix('./splicemodels/splice5sequences');
$m->{score5_me2x5}=$m->score5_makescorematrix('./me2x5');
$m->{score3_metables}=$m->score3_makemaxentscores;
while (<STDIN>) {
    chomp;
    my ($kind,$ref,$alt)=split;
    my $run=$kind eq 'donor' ? 'score5' : 'score3';
    my ($a,$b)=($m->$run($ref),$m->$run($alt));
    printf("%.17g %.17g %.17g %.3f %.3f %.3f\\n",$a,$b,$a-$b,$a,$b,$a-$b);
}
"""


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("plugin", "models", "table", "fasta", "scores", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--perl", default="perl")
    args = parser.parse_args()
    src = args.plugin.read_bytes()
    assert hashlib.sha256(src).hexdigest() == PLUGIN_SHA
    assert digest(args.table) == "b5cd213eaadb4f77926c13e54ca0ead0967082eb238ea1dd529fdc7f354d330c"
    assert digest(args.fasta) == "c1dd87068c254eb53d944f71e51d1311964fce8de24d6fc0effc9c61c01527d4"
    targets, _ = enumerate_windows(list(table(args.table)))
    windows = allele_windows(args.fasta, targets)
    program = HEADER + src[src.index(b"sub score5 {"):]
    keys = sorted(windows)
    data = "".join(f"{k[1]} {windows[k][0]} {windows[k][1]}\n" for k in keys).encode("ascii")
    p = subprocess.run([args.perl, "-e", program.decode("utf8")], cwd=args.models, input=data,
                       check=True, capture_output=True, timeout=120)
    assert not p.stderr, p.stderr[:300]
    values = p.stdout.decode("ascii").splitlines()
    assert len(values) == len(keys) == 846
    with args.scores.open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    by_key = {(int(row["record"]), row["site"]): row for row in rows}
    assert len(rows) == len(by_key) and set(by_key) == set(keys)
    error = 0
    for key, line in zip(keys, values, strict=True):
        parts, actual = line.split(), by_key[key]
        assert len(parts) == 6
        for i, field in enumerate(("ref_score", "alt_score", "diff")):
            delta = abs(float(parts[i]) - float(actual[field]))
            assert math.isfinite(delta) and delta < 1e-11, (key, field, delta)
            error = max(error, delta)
        for i, field in enumerate(("MaxEntScan_ref", "MaxEntScan_alt", "MaxEntScan_diff")):
            assert actual[field] == parts[i + 3], (key, field)
    result = dict(plugin_sha256=PLUGIN_SHA, scores_sha256=digest(args.scores), runner_sha256=digest(Path(__file__)),
                  plugin_output_sha256=hashlib.sha256(p.stdout).hexdigest(), max_absolute_error=error,
                  comparisons=len(keys)*3, rounded_matches=len(keys)*3, scope="Release 116 numerical routines only")
    with args.out.open("x", encoding="utf8") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(result)


if __name__ == "__main__":
    main()
