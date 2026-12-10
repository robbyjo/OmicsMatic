"""Compare native MosCoverY v1 to its release R script/report and a separate interval-join oracle."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import random
import re
import statistics
import subprocess
from collections import defaultdict

PIN = "9244f6760b0a3200ad45389a65798217a05a49dc"
NORMAL = "b252d2ef8637c6fba601bb10c3e131571134916af2c1cc246900d3c6481c1721"
REPORT = "b4c39f8a33b3c3e8c5fe575c9f168ad1d70ff18c8defce8473a673c997808d91"
GROUPS = "856359a0390f6ecd26eca5ea53bcf264e81a118363cbb8c38233803a04fe103e"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lines(path):
    with (gzip.open if path.name.endswith(".gz") else open)(path, "rt") as stream:
        return [line.rstrip("\r\n").split() for line in stream if line.strip() and not line.startswith("#")]


def number(value):
    return math.nan if str(value) in ("NA", "NaN") else float(value)


def difference(a, b):
    a, b = number(a), number(b)
    if math.isfinite(a) and math.isfinite(b):
        assert abs(a - b) <= 1e-12 * max(1, abs(b)), (a, b)
        return abs(a - b)
    assert a == b or math.isnan(a) and math.isnan(b), (a, b)
    return 0


def median(values):
    if not values or any(math.isnan(x) for x in values):
        return math.nan
    return statistics.median(values)


def divide(x, y):
    if y == 0:
        return math.inf if x > 0 else math.nan
    return x / y


def run(args, log, expect=0, cwd=None):
    finished = subprocess.run([str(x) for x in args], cwd=cwd, capture_output=True, text=True)
    log.write_text(finished.stdout + finished.stderr)
    assert finished.returncode == expect, (args, finished.returncode, log, finished.stderr[-750:])
    return finished.returncode


def write(path, rows):
    payload = "".join("\t".join(map(str, row)) + "\n" for row in rows)
    if path.name.endswith(".gz"):
        path.write_bytes(gzip.compress(payload.encode(), mtime=0))
    else:
        path.write_text(payload)


def read_table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def prepare_normal(case, groups, regions):
    case.mkdir()
    write(case / "groups.tsv", groups)
    write(case / "716.regions.bed.gz", regions)


def oracle(groups, regions):
    index = defaultdict(list)
    labels = [r[4] for r in groups if r[4] != "NA"]
    try:
        numeric = all(math.isfinite(float(v)) for v in labels)
    except ValueError:
        numeric = False
    for row, (chrom, a, b, flag, label) in enumerate(groups, 1):
        key = float(label) if numeric and label != "NA" else label
        index[chrom, int(a), int(b)].append((row, int(flag), key))
    values, targets = defaultdict(list), {}
    joined = 0
    for r, (chrom, a, b, depth) in enumerate(regions, 1):
        for s, flag, label in index[chrom, int(a), int(b)]:
            joined += 1
            if flag == 0:
                values[label].append(number(depth))
            if chrom == "chrY":
                targets[r, s] = (number(depth), label)
    expected = {}
    for k, (depth, label) in targets.items():
        controls = median(values[label])
        expected[k] = [depth, controls, divide(depth, controls)]
    return expected, median([v[2] for v in expected.values()]), joined


def normalize_case(case, measured, g, r, script, jar):
    prepare_normal(case, g, r)
    run(["Rscript", "--vanilla", script, "716.regions.bed.gz", "groups.tsv"], case / "direct.log", cwd=case)
    output = case / "native"
    run(["java", "-jar", jar, "moscovery", "normalize", "--id", "716",
         "--groups", case / "groups.tsv", "--regions", case / "716.regions.bed.gz", "--out", output], case / "native.log")
    original = lines(case / "out_files/normYcov.716.txt")
    native = read_table(output / "score.tsv")
    assert len(original) == len(native) == 1 and original[0][0] == native[0]["id"] == "716"
    targets, expected_score, joined = oracle(g, r)
    observed = read_table(output / "targets.tsv")
    assert len(observed) == len(targets)
    err = 0
    for row in observed:
        expected = targets.pop((int(row["regions_row"]), int(row["groups_row"])))
        for key, ref in zip(("coverage", "median_norm", "chrY_norm"), expected):
            err = max(err, difference(row[key], ref))
    assert not targets
    native_score = number(native[0]["chrY_norm"])
    return dict(measured=measured, group_rows=len(g), region_rows=len(r), inner_join_rows=joined, y_target_rows=len(observed),
                source_score_max_abs_difference=difference(native_score, original[0][1]), target_oracle_max_abs_difference=err,
                score_oracle_max_abs_difference=difference(native_score, expected_score),
                output_class="NA" if math.isnan(native_score) else "infinite" if math.isinf(native_score) else "finite",
                zero_denominators=sum(number(x["median_norm"]) == 0 for x in observed),
                missing_denominators=sum(math.isnan(number(x["median_norm"])) for x in observed))


def cohort_case(case, scores, rsource, jar, expected=0):
    case.mkdir()
    table = case / "scores.tsv"
    write(table, [["id", "chrY_norm"], *[(f"s{i:03d}", v) for i, v in enumerate(scores)]])
    code = ('loy_data <- read.delim("scores.tsv", colClasses=c("character","numeric"))\n'
            + rsource + '\noptions(digits=17)\n'
            + 'write.table(loy_data,"literal.tsv",row.names=FALSE,sep="\\t",quote=FALSE)\n'
            + 'writeLines(sprintf("%.17g",as.numeric(threshold)),"threshold.txt")\n')
    script = case / "oracle.R"
    script.write_text(code)
    run(["Rscript", "--vanilla", script], case / "oracle.log", expect=0 if expected == 0 else 1, cwd=case)
    out = case / "native"
    run(["java", "-jar", jar, "moscovery", "estimate", "--scores", table, "--out", out],
        case / "native.log", expect=expected)
    if expected:
        assert not (out / "estimates.tsv").exists() and (out / "WARNINGS.md").exists()
        return dict(rows=len(scores), direct_exit=1, packaged_exit=expected, no_estimates=True)
    df = read_table(out / "estimates.tsv")
    literal = read_table(case / "literal.tsv")
    assert len(df) == len(literal) == len(scores)
    errors = [0]
    cases, distinct, strict_equal = 0, 0, 0
    cohort = read_table(out / "cohort.tsv")[0]
    expected_threshold = number((case / "threshold.txt").read_text().strip())
    errors.append(difference(cohort["threshold"], expected_threshold))
    for v, ref in zip(df, literal):
        assert v["id"] == ref["id"]
        for a,b in [("chrY_norm","chrY_norm"),("chrY_norm_scaled","chrY_norm_scaled"),("mLOY_bin","mLOY_bin"),("mLOY_CF_script","mLOY_CF")]:
            errors.append(difference(v[a], ref[b]))
        x = number(ref["chrY_norm_scaled"])
        equation = 1 if x <= 0 else 0 if x >= .5 else 1 - 2*x
        errors.append(difference(v["mLOY_CF_equation"], equation))
        cases += v["mLOY_bin"] == "1"
        strict_equal += x == expected_threshold
        distinct += number(ref["mLOY_CF"]) != equation
    return dict(rows=len(df), direct_exit=0, packaged_exit=0, fields_max_abs_difference=max(errors),
                cases_below_threshold=cases, two_fraction_definitions_differ=distinct, equal_to_threshold=strict_equal)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", required=True, type=Path)
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--measured", nargs=3, action="append", required=True, metavar=("NAME","GROUPS","REGIONS"))
    a = p.parse_args()
    script = (a.source / "scripts/4_NormalizeByGCcontentGroups.R").resolve()
    notebook = a.source / "scripts/6_mLOY_analysis.Rmd"
    groups_path = a.source / "resources/exome_capture_matched_intervals.groups.bed"
    assert digest(script) == NORMAL and digest(notebook) == REPORT and digest(groups_path) == GROUPS
    a.out = a.out.resolve()
    a.out.mkdir()
    jar = a.jar.resolve()
    g = lines(groups_path)
    rng = random.Random(216)
    full = [(c, s, e, rng.randrange(1, 300) if flag == "0" else rng.randrange(0, 150)) for c,s,e,flag,k in g]
    rng.shuffle(full)
    small = [("chr1",0,5,0,"1"),("chr1",6,9,0,"1"),("chr2",1,4,0,"2"),
             ("chrY",0,2,1,"1"),("chrY",4,9,1,"2"),("chrY",10,11,1,"2")]
    depths = [(*r[:3], n) for r,n in zip(small, [8,12,2,5,0,1])]
    cases={"source-panel-controlled":(g,full),"two-subclasses":(small,depths),
           "duplicate-join":(small+[small[0],small[3]], depths+[(*small[0][:3],3),depths[3]]),
           "zero-control":(small,[(c,s,e,0 if c=='chr2' else d) for c,s,e,d in depths if s!=4]),
           "zero-over-zero":(small,[(c,s,e,0 if c=='chr2' else d) for c,s,e,d in depths]),
           "unmatched-control":(small,[r for r in depths if r[0]!='chr2']),
           "missing-depth":(small,[(c,s,e,'NA' if c=='chr1' else d) for c,s,e,d in depths]),
           "no-overlap":(small,[('Y',0,1,7)]),
           "literal-chromosome":([('chrY',0,2,0,'a'),('Y',0,2,1,'a')],[('chrY',0,2,3),('Y',0,2,15)])}
    measurements = {}
    for name,group,region in a.measured:
        assert re.fullmatch(r"[a-zA-Z0-9_-]+",name) and name not in cases
        gp,rp = Path(group),Path(region)
        cases[name] = lines(gp),lines(rp)
        measurements[name] = dict(group_sha256=digest(gp),coverage_sha256=digest(rp))
    nc = {}
    for name,(groups,regions) in cases.items():
        nc[name] = normalize_case(a.out/name, name in measurements, groups, regions, script, jar)
    chunks = re.findall(r"\x60{3}\{r[^}]*\}\s*\n(.*?)\x60{3}",notebook.read_text(),re.S)
    model_chunks = [c for c in chunks if c.lstrip().startswith(("loy_data$chrY_norm_scaled","loy_data$mLOY_CF"))]
    assert len(model_chunks)==2
    code = "\n".join(model_chunks)
    cohorts = {"strict-threshold":[0,.75,.75,1.25,1.25],"both-fractions":[0,.5,.75,.75,1],
               "singleton":[.73],"empty":[],"all-tied":[.25]*7,
               "controlled-cohort":[round(rng.gauss(.47,.08),3) for i in range(301)],
               "infinite-upper-tail":[.2,.5,.6,1,"Inf"],"missing":["NA",.5]}
    ec = {n:cohort_case(a.out/n,s,code,jar,2 if n=="missing" else 0) for n,s in cohorts.items()}
    assert ec["strict-threshold"]["equal_to_threshold"]==1 and ec["both-fractions"]["two_fraction_definitions_differ"]>=2
    assert nc["source-panel-controlled"]["y_target_rows"]==173 and nc["unmatched-control"]["output_class"]=="NA"
    result = dict(status="PASS",jar_sha256=digest(jar),source_commit=PIN,
                  normalizer_sha256=NORMAL,analysis_notebook_sha256=REPORT,reference_groups_sha256=GROUPS,
                  extracted_analysis_chunk_sha256=hashlib.sha256(code.encode()).hexdigest(),
                  normalizations=nc,cohorts=ec,measured_inputs=measurements)
    (a.out/"NATIVE-QUALIFICATION.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("PASS",len(nc),"normalizations and",len(ec),"cohorts")

if __name__ == "__main__":
    main()
