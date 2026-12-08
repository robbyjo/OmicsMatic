"""Compare native methods with the unmodified v1.10.1 Perl utilities on observed human data."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

IDENTITY = ("#FusionName", "LeftGene", "LeftBreakpoint", "RightGene", "RightBreakpoint")
PINNED = {
    "PerlLib/FusionEM.pm": "234704893a1077400f1ab8b18c1803e1f456e3d140e7d8e0eeb70db2ae071d9d",
    "util/incorporate_FFPM_into_final_report.pl": "03cac6ea0a83bec0fca0216ffa1af5921966efe84e1ef7c9f6cff13a4a818891",
    "util/filter_by_min_FFPM.pl": "f9c1d46b368c000a47de13a1ee2689924f69728e5d61bcdff6db7d4bde030b9d",
}


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as stream:
        r = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        return list(r.fieldnames), list(r)


def write(path, header, rows):
    with path.open("w") as stream:
        stream.write("\t".join(header) + "\n")
        for row in rows:
            stream.write("\t".join(row[k] for k in header) + "\n")


def command(cmd, log, stdout=None):
    with log.open("a") as err:
        if stdout:
            with stdout.open("w") as out:
                subprocess.run(list(map(str, cmd)), check=True, stdout=out, stderr=err)
        else:
            subprocess.run(list(map(str, cmd)), check=True, stdout=err, stderr=err)


def compare(name, case, root, release, jar):
    folder = root / name
    folder.mkdir()
    log = folder / "comparison.log"
    pred, junctions = Path(case["predictions"]), Path(case["junctions"])
    keys, rows = read(pred)
    stripped = [x for x in keys if x not in ("est_J", "est_S", "FFPM")]
    write(folder / "candidates.tsv", stripped, rows)
    bulk = 0
    op = gzip.open if str(junctions).endswith(".gz") else open
    with op(junctions, "rt") as stream:
        for line in stream: last = line
        assert last.startswith("# Nreads ")
        bulk = int(last.split()[2])
    source = folder / "source-estimates.tsv"
    command(["perl", "-I" + str(release / "PerlLib"), Path(__file__).with_name("native_oracle.pl"),
             folder / "candidates.tsv"], log, source)
    java = ["java", "-jar", jar, "star-fusion"]
    command([*java,"assign","--predictions",folder / "candidates.tsv","--out",folder / "allocated"],log)
    native_header, allocated = read(folder / "allocated/predictions.tsv")
    _, expected = read(source)
    assert len(expected) == len(rows) == len(allocated)
    fragments = collections.Counter()
    total_j = total_s = 0.
    prior_estimates = discrepancies = 0
    for inp, obs, ref in zip(rows, allocated, expected):
        assert "::".join(inp[k] for k in IDENTITY) == ref["isoform"]
        assert obs["est_J"] == ref["est_J"] and obs["est_S"] == ref["est_S"]
        assert all(inp[k] == obs[k] for k in stripped)
        if inp.get("est_J") not in (None,"NA") and inp.get("est_S") not in (None,"NA"):
            prior_estimates += 1
            discrepancies += (float(inp["est_J"]),float(inp["est_S"])) != (float(ref["est_J"]),float(ref["est_S"]))
        inp["est_J"], inp["est_S"] = ref["est_J"], ref["est_S"]
        total_j += float(obs["est_J"]); total_s += float(obs["est_S"])
        js = {n[:-2] if n.endswith(("/1","/2")) else n for n in inp["JunctionReads"].split(",") if n != "."}
        ss = {n for n in inp["SpanningFrags"].split(",") if n != "."}
        fragments.update(js | ss)
    original_counts = folder / "original-estimated-candidates.tsv"
    write(original_counts, native_header, rows)
    original_ffpm = folder / "source-ffpm.tsv"
    command(["perl",release / "util/incorporate_FFPM_into_final_report.pl", original_counts, bulk],log,original_ffpm)
    command([*java,"ffpm","--predictions",folder / "allocated/predictions.tsv","--junctions",junctions,
             "--out",folder / "normalized"],log)
    native_ffpm = folder / "normalized/predictions.tsv"
    assert native_ffpm.read_bytes() == original_ffpm.read_bytes()
    threshold_rows = {}
    for threshold in ("0.1", "1", "10"):
        command(["perl",release / "util/filter_by_min_FFPM.pl",original_ffpm,threshold],log)
        original_pass = Path(str(original_ffpm) + ".minFFPM." + threshold + ".pass")
        output = folder / ("filter-" + threshold)
        command([*java,"filter-ffpm","--predictions",native_ffpm,"--min-ffpm",threshold,"--out",output],log)
        assert original_pass.read_bytes() == (output / "predictions.tsv").read_bytes()
        threshold_rows[threshold] = len(read(original_pass)[1])
    return dict(isoforms=len(rows), fragments=len(fragments), shared_fragments=sum(n>1 for n in fragments.values()),
                reported_junction_sum=round(total_j,2), reported_spanning_sum=round(total_s,2),
                library_fragments=bulk, kept_by_threshold=threshold_rows, stored_estimate_rows=prior_estimates,
                stored_estimates_different_after_reallocation=discrepancies, original_counts_sha256=sha(original_counts),
                original_ffpm_sha256=sha(original_ffpm), native_ffpm_sha256=sha(native_ffpm),
                source_candidates_sha256=sha(pred), source_junctions_sha256=sha(junctions))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("cases","release","jar","out"):parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    for name,digest in PINNED.items(): assert sha(args.release/name)==digest
    args.out.mkdir(parents=True,exist_ok=False)
    cases=json.loads(args.cases.read_text())
    results={name:compare(name,case,args.out,args.release,args.jar) for name,case in cases.items()}
    result=dict(status="PASS",jar_sha256=sha(args.jar),release="1.10.1",pinned_oracles=PINNED,cases=results)
    (args.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
