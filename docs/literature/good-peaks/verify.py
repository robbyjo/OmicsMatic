# SPDX-License-Identifier: GPL-3.0-or-later
"""P163 comparison with the pinned numerical statements of GoodpeaksScript.R."""
import argparse
from collections import Counter
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import random
import shutil
import struct
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

VERSION = "b31e38111237040b645deb1c23d9dc971b867727"
LABEL_VERSION = "42375e1c12d261d24e9c18bd1f1093e6d07c467f"
RAW = "https://raw.githubusercontent.com/steidl-lab/rePU.1sitioning/"
ARTICLE = "PMC11525197.1.xml"
SCRIPT = "GoodpeaksScript.R"
LABELS = "MOLM13_all_022023_Granges.rds"
SOURCES = {
    SCRIPT: (RAW+VERSION+"/"+SCRIPT, "437bd926f9ab8b1ac4213824c5b58831cc5bb6ed1a2830b1722ca906fab0252b"),
    ARTICLE: ("https://pmc-oa-opendata.s3.amazonaws.com/PMC11525197.1/"+ARTICLE,
              "95901e9a6203e1445720446e53ef815ee555cf3b396ce8886ad0e3de6b0b5488"),
    LABELS: (RAW+LABEL_VERSION+"/Data/"+LABELS, "77be31912bd7a644d71e07879c1f77a98efaf9579bad4c08aa7d5bfe0eb3bab3"),
}

# Evaluate only the original scalar/vector statistical statements. In the harness
# x[mask] selects rows, as in the source container. No upstream file import.
CONTROL = r"""
src = readLines("GoodpeaksScript.R", warn=FALSE)
asRows = function(df) structure(df, class=c("byrow","data.frame"))
"[.byrow" = function(x,i) {class(x)="data.frame"; x[i,,drop=FALSE]}
run = function(tag,minPeakScore,FCcutoff,minSummit) {
  MergedPeaks = asRows(read.delim("screen.tsv"))
  eval(parse(text=src[129]))
  writeLines(MergedPeaks$id, paste0(tag,".kept"))
  MergedPeaks = asRows(read.delim("totals.tsv"))
  eval(parse(text=src[c(145,148:151)]))
  ref = data.frame(id=MergedPeaks$id, Log2FC=sprintf("%.17g",MergedPeaks$Log2FC),
                   Change=MergedPeaks$Change)
  write.table(ref, paste0(tag,".ref"), sep="\t", quote=FALSE, row.names=FALSE)
}
run("p163",7.5,4,3)
run("script-default",50,3,5)
run("alternate",7.5,4,2.5)
run("chip-note",50,3,15)
MergedPeaks = read.delim("labels.tsv")
freq = eval(parse(text=src[152]))
write.table(as.data.frame(freq),"published.ref",quote=FALSE,sep="\t",row.names=FALSE)
"""


def check(valid, message):
    if not valid:
        raise ValueError(message)


def fetch(source, name):
    link, expected = SOURCES[name]
    local = source / name
    if local.is_file():
        data = local.read_bytes()
    else:
        with urllib.request.urlopen(link, timeout=90) as r:
            data = r.read()
    check(sha256(data).hexdigest() == expected, "Digest mismatch for "+name)
    return data


def write(path, data):
    with path.open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(data)


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def published(data):
    # Fixed XDR string vector in this exact, pinned object. Read only Change.
    blob = gzip.decompress(data)
    n = 35789
    start = struct.pack(">II", 16, n) + struct.pack(">II", 0x40009, 6) + b"Gained"
    check(blob.count(start) == 1, "Expected one serialized label vector")
    i = blob.index(start) + 8
    for j in range(n):
        kind, size = struct.unpack_from(">II", blob, i)
        check(kind == 0x40009 and size in (4, 6, 9), "Expected a category string")
        label = blob[i+8:i+8+size].decode("ascii")
        check(label in ("Gained", "Lost", "Unchanged"), "Unexpected category")
        yield [f"x{j}", label]
        i += 8 + size
    check(b"Change" in blob[i:i+512], "Missing category field name")


def synthetic():
    rng = random.Random(163)
    scores = [0, 7.5, 7.4999, 7.5001, 50, 49.9999, 50.0001] + [rng.randrange(10000)/100 for _ in range(600)]
    data = [[0,0,0,0], [1,3,1,3], [2,8,1,8], [8,2,8,2], [0,16,0,16], [16,0,16,0],
            [0.5,4,0.5,4], [4,0.5,4,0.5], [6,18,6,18], [18,6,18,6]]
    for limit in (2.5, 3, 5, 15):
        for x in (limit-0.01, limit, limit+0.01):
            data.extend([[50,5,x,0.5],[5,50,0.5,x]])
    for _ in range(1200):
        a, b = (rng.randrange(5000)/16 for _ in range(2))
        data.append([a,b,min(a,rng.randrange(600)/16),min(b,rng.randrange(600)/16)])
    return [["s"+str(i),k] for i,k in enumerate(scores)], [["t"+str(i),*v] for i,v in enumerate(data)]


def verify(args, root):
    paper = "".join(ET.fromstring(fetch(args.source, ARTICLE)).itertext())
    check("minimum intensity of >7.5, minimum fold change of >4 and minimum summit of >3" in paper,
          "P163 article thresholds missing")
    (root / SCRIPT).write_bytes(fetch(args.source, SCRIPT))
    write(root / "labels.tsv", [["id", "Change"], *published(fetch(args.source, LABELS))])
    scores, totals = synthetic()
    header = "id VEH_sum DB_sum VEH_max DB_max".split()
    write(root / "screen.tsv", [["id", "score"], *scores])
    write(root / "totals.tsv", [header, *totals])
    (root / "check.R").write_text(CONTROL, encoding="utf-8")
    subprocess.run([args.rscript, "--vanilla", "check.R"], cwd=root, check=True, timeout=90)

    def call(tag, mode, source, profile=None, expected=0):
        out = root / tag
        cmd = [args.java, "-jar", args.jar, "good-peaks", mode, "--input", root / source, "--out", out]
        if profile:
            cmd += ["--profile", profile]
        run = subprocess.run(cmd + ["--no-config", "--no-log"], cwd=root, capture_output=True, timeout=90)
        check(run.returncode == expected, (tag,run.returncode,run.stderr[-500:]))
        check(json.loads((out / "analysis-status.json").read_bytes())["exit_code"] == expected, tag)
        if expected:
            check((b"SKIP3" if expected == 3 else b"FAIL2") in run.stderr, tag)
            check(not list(out.glob("*.tsv")), tag)
        return out

    def summary(out, counts):
        n = sum(counts.values())
        report = table(out / "summary.tsv")
        check([r["Change"] for r in report] == ["Gained","Lost","Unchanged"], "Category order")
        for r in report:
            k = counts[r["Change"]]
            check(int(r["count"]) == k and int(r["classified"]) == n, "Category frequency")
            check(float(r["fraction"]) == k/n if n else r["fraction"] == "NA", "Category denominator")

    profiles, errors = {}, []
    for tag in ("p163", "script-default", "alternate", "chip-note"):
        screen = call(tag+"-screen", "screen", "screen.tsv", tag)
        kept = (root / (tag+".kept")).read_text().splitlines()
        decisions = table(screen / "scores.tsv")
        check([r["id"] for r in decisions] == [row[0] for row in scores], tag)
        check([r["id"] for r in decisions if r["decision"] == "keep"] == kept, "Score mask "+tag)
        comp = call(tag+"-compare", "compare", "totals.tsv", tag)
        ref = table(root / (tag+".ref"))
        audit = table(comp / "summits.tsv")
        check([r["id"] for r in audit] == [row[0] for row in totals], tag)
        check([r["id"] for r in audit if r["decision"] == "keep"] == [r["id"] for r in ref], "Summit mask "+tag)
        observed = table(comp / "changes.tsv")
        check(len(ref) == len(observed), "Number of classified rows")
        for r,s in zip(ref, observed):
            check((r["id"],r["Change"]) == (s["id"],s["Change"]), (tag,r,s))
            errors.append(abs(float(s["Log2FC"]) - float(r["Log2FC"])))
            a,b = float(s["VEH_sum"]), float(s["DB_sum"])
            check(float(s["ratio"]) == max(b,1)/max(a,1), s)
        counts = Counter(r["Change"] for r in ref)
        summary(comp, counts)
        profiles[tag] = dict(scores_passed=len(kept), classified=len(ref), categories=counts)
    check(max(errors) < 5e-14, "R log2 error")
    public = call("public", "summarize", "labels.tsv")
    reference = {r["Var1"]:int(r["Freq"]) for r in table(root / "published.ref")}
    check(reference == {"Gained":5318, "Lost":6770, "Unchanged":23701}, "Published labels")
    summary(public, reference)
    write(root / "low.tsv", [header, ["x",2,3,2,3]])
    empty = call("empty", "compare", "low.tsv", "p163")
    summary(empty, Counter())
    check("No summary passed" in (empty / "WARNINGS.md").read_text(), "Missing warning")
    write(root / "invalid.tsv", [header, totals[3], ["x","NA",2,3,3]])
    call("invalid", "compare", "invalid.tsv", "p163", 2)
    write(root / "duplicate.tsv", [["id","score"],scores[0],scores[0]])
    call("duplicate", "screen", "duplicate.tsv", "p163", 2)
    call("missing", "screen", "absent.tsv", "p163", 3)
    return dict(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(), source_sha256={k:v[1] for k,v in SOURCES.items()},
                script_commit=VERSION, labels_commit=LABEL_VERSION, profiles=profiles, scores_per_profile=len(scores),
                summaries_per_profile=len(totals), r_log2_checks=len(errors), max_abs_error=max(errors),
                published_label_counts=reference, published_intensity_recalculation=False,
                diagnostics={"missing":3,"duplicate":2,"invalid":2,"no_retained_summaries":0})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--"+key, required=True, type=lambda p:Path(p).absolute())
    parser.add_argument("--rscript", default=shutil.which("Rscript"))
    args = parser.parse_args()
    check(args.rscript, "Supply --rscript PATH")
    check(not args.out.exists(), "Choose a new result file")
    with tempfile.TemporaryDirectory(dir=args.source, prefix="good-peaks-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(result["r_log2_checks"], result["max_abs_error"])
