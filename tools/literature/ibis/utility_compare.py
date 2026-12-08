"""Compare Java map preparation, SEG/BSEG kinship and directional segment overlap on measured genotypes."""
import argparse
from collections import Counter
import csv
import hashlib
from itertools import zip_longest
import json
from math import isclose
from pathlib import Path
import subprocess


def checksum(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def execute(cmd, log):
    with log.open("w") as f:
        subprocess.run([str(x) for x in cmd], stdout=f, stderr=subprocess.STDOUT, check=True)


def thin(root, original, bin_dir):
    base = root / "reference-comparison"
    base.mkdir(exist_ok=True)
    obs = original / "observed"
    execute(["awk", "-f", bin_dir / "maplen.awk", obs / "cohort.bim"], base / "map-length.tsv")
    for fraction in ["0.75", "0.5", "0.25"]:
        prefix = str(base / ("panel-" + fraction))
        execute(["plink2", "--bfile", obs / "cohort", "--thin", fraction, "--seed", "1078", "--threads", "1",
                 "--make-bed", "--out", prefix], Path(prefix + "-build.log"))
        execute([bin_dir / "ibis", "-bfile", prefix, "-2", "-t", "1", "-o", prefix], Path(prefix + "-ibis.log"))


def segments(path):
    with path.open() as f:
        return [(tuple(sorted((v[0], v[1]))), v[2], float(v[6]), float(v[7])) for line in f if (v := line.split())]


def expected(queries, candidates):
    bins = [[], [], [], []]
    for key, ch, start, end in queries:
        length = end - start
        if length < 5:
            continue
        possible = [max(0, min(end, e) - max(start, s)) for pair, c, s, e in candidates if pair == key and c == ch]
        overlap = max(possible, default=0)
        bins[sum(length >= cut for cut in [6, 8, 12])].append((length, 2 * overlap >= length))
    return [(len(values), sum(hit for _, hit in values), sum(v for v, _ in values),
             sum(v for v, hit in values if hit)) for values in bins]


def check_thinned(obs, prefix):
    sample_count = len((obs / "cohort.fam").read_text().splitlines())
    assert (obs / "cohort.fam").read_text().split() == prefix.with_suffix(".fam").read_text().split()
    width = (sample_count + 3) // 4
    checked = 0
    with (obs / "cohort.bim").open() as markers, (obs / "cohort.bed").open("rb") as bed, \
            prefix.with_suffix(".bim").open() as reduced, prefix.with_suffix(".bed").open("rb") as newbed:
        assert bed.read(3) == newbed.read(3) == bytes([108, 27, 1])
        current = next(reduced, None)
        for line in markers:
            chunk = bed.read(width)
            if current is None:
                continue
            full, row = line.split(), current.split()
            if full[0:2] != row[0:2] or full[3:] != row[3:]:
                continue
            assert abs(float(full[2]) - float(row[2])) < .00051
            assert chunk == newbed.read(width)
            checked += 1
            current = next(reduced, None)
        assert current is None and bed.read(1) == newbed.read(1) == b""
    return checked


def compare(args):
    work = args.work
    obs, direct = args.original / "observed", args.original / "direct"
    dest = args.out or work
    if args.out is not None:
        dest.mkdir()
    run = dest / "packaged"
    run.mkdir()
    def java(op, name, *flags):
        dest = run / name
        execute(["java", "-Xmx1500m", "-jar", args.jar, "ibis", op, *flags, "--out", dest, "--no-config"], run / (name + ".log"))
        return dest
    listing = dest / "map-list"
    listing.write_text("".join(str(obs / f"map{i}.tsv") + "\n" for i in range(1, 23)))
    comparison = {}
    mapped = java("add-map", "mapped", "--markers", obs / "autosomes.bim", "--map-list", listing, "--unit", "cm")
    max_error, count = 0, 0
    with (mapped / "mapped.bim").open() as a, (obs / "cohort.bim").open() as b:
        for new, old in zip_longest(a, b):
            x, y = new.split(), old.split()
            assert x[:2] == y[:2] and x[3:] == y[3:]
            max_error = max(max_error, abs(float(x[2]) - float(y[2])))
            count += 1
    assert count == 693051 and max_error < 1e-10
    comparison["map"] = dict(markers=count, chromosomes=22, maximum_cm_difference=max_error,
                              out_of_map=int(len((mapped/"outside-map.tsv").read_text().splitlines())-1))
    length = java("map-length", "length", "--markers", obs / "cohort.bim")
    exact = (work / "reference-comparison/map-length.tsv").read_text().splitlines()[-1].split()
    assert (length / "map-length.tsv").read_text().splitlines()[-1].split() == exact
    map_cm = exact[0]
    comparison["map_length"] = dict(total_cm=float(map_cm), shortest_cm=float(exact[1]), chromosomes=int(exact[2]))
    kinship = []
    for case, file in [("default-text", direct / "extended/ibis.seg"), ("default-binary", direct / "binary/ibis.bseg"),
                       ("sensitive-text", direct / "sensitive/ibis.seg"), ("sensitive-binary", direct / "sensitive-binary/ibis.bseg")]:
        original = run / (case + ".original.tsv")
        with original.open("w") as table, (run / (case + ".original.log")).open("w") as log:
            subprocess.run([args.bin_dir / "seg2coef", map_cm, obs / "cohort.fam", file], stdout=table, stderr=log, check=True)
        result = java("coefficients", case, "--fam", obs / "cohort.fam", "--segments", file, "--map-length-cm", map_cm)
        before = original.read_text().splitlines()
        after = (result / "coefficients.tsv").read_text().splitlines()
        assert before[0] == after[0] and Counter(before[1:]) == Counter(after[1:])
        kinship.append(dict(profile=case, pairs=len(after)-1, reported_segments=sum(int(r.split()[4]) for r in after[1:]),
                            positive_ibd2_fractions=sum(float(r.split()[3])>0 for r in after[1:]), input_sha256=checksum(file)))
    comparison["kinship"] = kinship
    truth_file = direct / "extended/ibis.seg"
    truth = segments(truth_file)
    panels = []
    for f in ["0.75","0.5","0.25"]:
        # with_suffix would treat the fractional label as a suffix; append a placeholder first.
        prefix = work / "reference-comparison" / ("panel-" + f + ".placeholder")
        n = check_thinned(obs, prefix)
        calls_file = prefix.with_suffix(".seg")
        callset = segments(calls_file)
        output = java("evaluate", "thin-"+f, "--truth", truth_file, "--calls", calls_file)
        rows = list(csv.DictReader((output/"metrics.tsv").open(), delimiter="\t"))
        assert len(rows) == 8
        summary = {}
        for side, a, b, measured in [("recall",truth,callset,rows[:4]),("precision",callset,truth,rows[4:])]:
            for vals, row in zip(expected(a,b), measured, strict=True):
                total, hits, cm, matched_cm = vals
                assert row["metric"] == side and int(row["segments"]) == total and int(row["matched"]) == hits
                for label, value in [("total_cm",cm),("matched_segment_cm",matched_cm)]:
                    assert isclose(float(row[label]),value,abs_tol=1e-9)
                assert (float(row["segment_fraction"]) == hits/total if total else row["segment_fraction"] == "NA")
                assert (isclose(float(row["length_weighted_fraction"]),matched_cm/cm,abs_tol=1e-12)
                        if total else row["length_weighted_fraction"] == "NA")
            summary[side] = [{"bin_cm":r["bin_cm"], "matched":int(r["matched"]), "total":int(r["segments"])} for r in measured]
        panels.append(dict(thinning_probability=f, seed=1078, retained_markers=n, calls=len(callset), **summary))
    comparison["panel_density"] = dict(full_panel_markers=count, full_panel_calls=len(truth), paired_panels=panels,
        interpretation="Fixed-seed SNP thinning of the measured Armenian array. Reference is a full-density IBIS call set. This measures concordance under changed marker density; P078 downsampled sequencing coverage.")
    comparison["status"] = "PASS"
    comparison["jar_sha256"] = checksum(args.jar)
    comparison["source_tool_sha256"] = {s:checksum(args.bin_dir/s) for s in ["seg2coef","maplen.awk","add-map-plink.pl","ibis"]}
    (dest/"UTILITIES-COMPARISON.json").write_text(json.dumps(comparison,indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation", choices=["thin","compare"])
    for k in ["work","original","bin-dir","jar"]:
        p.add_argument("--"+k, type=Path, required=k!="jar")
    p.add_argument("--out", type=Path, help="New output directory for a second artifact comparison")
    args = p.parse_args()
    if args.operation == "thin":
        thin(args.work,args.original,args.bin_dir)
    else:
        compare(args)
