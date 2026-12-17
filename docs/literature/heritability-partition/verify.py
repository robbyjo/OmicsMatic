"""R038 numerical controls from aggregate publication tables and synthetic annotations."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import statistics
import subprocess
import tempfile
import urllib.request
import zipfile

import openpyxl

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM"
SOURCE = {
    BASE + "3_ESM.xlsx": "36f08d977cb477a62208a1b92dc05cff138e6160ed5bcf1c2274a4e43c5ee3a4",
    BASE + "7_ESM.zip": "3cfa169382b7c3b1930b043465ef17831af2140ecc8996dc9d241fb1dd9c5518",
}
GROUPS = ("Coding", "NonCoding", "Outside")
SCOPES = ("All", "Common", "Rare")


def check(value, detail):
    if not value:
        raise ValueError(detail)


def download(url):
    with urllib.request.urlopen(url, timeout=90) as stream:
        data = stream.read(8_000_000)
    check(hashlib.sha256(data).hexdigest() == SOURCE[url], "Unexpected R038 source hash " + url)
    return io.BytesIO(data)


def jar_sha(path):
    with path.open("rb") as s:
        return hashlib.file_digest(s, "sha256").hexdigest()


def tsv(path, header, rows):
    with path.open("x", newline="", encoding="utf8") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(header.split())
        w.writerows(rows)
    return path


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(a, root, operation, name, source, *options, code=0):
    dest = root / name
    cmd = [a.java, "-jar", a.jar, "heritability-partition", operation, "--input", source,
           "--out", dest, "--no-log", "--no-config", *options]
    proc = subprocess.run(cmd, cwd=root, timeout=90, capture_output=True)
    check(proc.returncode == code, (name, proc.returncode, proc.stderr[-600:]))
    check(json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == code, name)
    if code:
        marker = "SKIP3" if code == 3 else "FAIL2"
        check(marker in (dest / "WARNINGS.md").read_text(encoding="utf8") and marker.encode() in proc.stderr
              and not list(dest.glob("*.tsv")), name)
    return dest


def tables():
    book = openpyxl.load_workbook(download(BASE+"3_ESM.xlsx"), read_only=True, data_only=True)
    try:
        st2, st9, st10 = [list(book.worksheets[i].values) for i in (2, 9, 10)]
    finally:
        book.close()
    coding = [r[0].strip() for r in st9[3:] if r[0]]
    noncoding = [r[1].strip() for r in st9[3:] if r[1]]
    check((len(coding), len(noncoding)) == (14, 10), "Changed ST9 definitions")
    maf = ["0.0001_0.001", "0.001_0.01", "0.01_0.1", "0.1_0.5"]
    counts = {}
    for m, ld, category, region, size, *_ in st2[19:43]:
        group = "Outside" if region == "Outside" else category
        check(group in GROUPS and ld in {"Low", "High"}, (category, region))
        counts[f"M{maf.index(m)+1}_{ld}_{group}"] = size
    totals = Counter()
    for k, base in enumerate(st2[5:13]):
        prefix = f"M{k//2+1}_" + base[1] + "_"
        check(base[2] == sum(counts[prefix+g] for g in GROUPS), "ST2 marginal mismatch " + prefix)
        for g in GROUPS:
            totals[g] += counts[prefix+g]
    check(totals == {"Coding": 289532, "NonCoding": 118564, "Outside": 40167108}, totals)
    check(sum(totals.values()) == 40575204, "Unexpected genome-wide denominator")
    return counts, coding, noncoding, st10[8:]


def classify(a, root, coding, noncoding):
    positives, negatives = itertools.cycle(coding), itertools.cycle(noncoding)
    records, positions, expected = [], [], {}
    # Forty-eight eligible points. Two observations per cell, using all 24 ST9 labels.
    for m, maf in enumerate(("0.0002", "0.001", "0.01", "0.5"), 1):
        for score in range(1, 13):
            group = GROUPS[(score-1) % 3]
            name = f"v{m}_{score}"
            pos = 100 if group == "Outside" else 105
            records.append([name, maf, score, "chr2", pos])
            expected[name] = f"M{m}_" + ("Low" if score <= 6 else "High") + "_" + group
            if group != "Outside":
                term = next(positives if group == "Coding" else negatives)
                positions.append({"variants": [{"vid": name, "transcripts": [{"consequence": [term]}]}]})
    records.append(["below", "0.0001", 999, "chr2", 104])
    calls = root / "categories.json.gz"
    with gzip.open(calls, "wt", encoding="utf8") as f:
        json.dump({"header": {}, "positions": positions, "genes": []}, f)
    bed = root / "targets.bed"
    bed.write_text("chr2\t100\t110\n", encoding="utf8")
    data = tsv(root/"variants.tsv", "id maf ld_score chr position", records[::-1])
    result = run(a, root, "classify", "labels", data, "--targets", bed, "--nirvana", calls)
    check({r["id"]: r["component"] for r in read(result/"assignments.tsv")} == expected, "ST9 split")
    seen = {r["component"]: int(r["n"]) for r in read(result/"counts.tsv")}
    check(seen == Counter(expected.values()), seen)
    check(all(float(r["median"]) == 6.5 for r in read(result/"ld.tsv")), "LD split")
    bad = tsv(root/"mixed.tsv", "id maf ld_score in_wes consequence", [
        ["v", 0.01, 20, 1, "intron_variant,synonymous_variant"]])
    run(a, root, "classify", "mixed", bad, code=2)
    run(a, root, "classify", "missing", root/"absent.tsv", code=3)
    return {"ST9_coding": len(coding), "ST9_non_coding": len(noncoding), "synthetic_eligible": len(expected),
            "strata": len(seen), "diagnostics": {"missing": 3, "mixed": 2}}


def select(component, scope):
    return scope == "All" or component.startswith(("M1_", "M2_")) == (scope == "Rare")


def coding_fraction(counts, scope):
    sizes = {key: v for key, v in counts.items() if select(key, scope)}
    return sum(v for key, v in sizes.items() if key.endswith("_Coding")) / sum(sizes.values())


def publication(a, root, rows, counts, count_path):
    with zipfile.ZipFile(download(BASE+"7_ESM.zip")) as archive:
        fig_a, fig_b = [list(csv.DictReader(io.StringIO(archive.read(
            "2025-01-00892B-f2/Figure2_"+panel+".csv").decode("utf8")))) for panel in "ab"]
    actual = {r["trait"]: float(r["per_SNP_h2_frac_pc"]) for r in fig_a if r["Coding"] == "Coding"}
    check(set(actual) == {r[0] for r in rows} and len(rows) == len(fig_b) == 34, "Trait set mismatch")
    table = tsv(root/"shares.tsv", "trait scope group share",
                [[trait, "All", "Coding", value] for trait, value in actual.items()])
    shares = run(a, root, "enrich", "from_shares", table, "--mode", "shares", "--counts", count_path)
    all_enrichments = {r["trait"]: float(r["enrichment"]) for r in read(shares/"enrichment.tsv")}
    max_error = max(abs(all_enrichments[row[0]]-row[2]) for row in rows)
    check(len(all_enrichments) == 34 and max_error <= 0.0005, "Figure 2a vs ST10 mismatch")
    # Figure 2b omits trait IDs. Match the rounded four-value tuple, rejecting ambiguity.
    def key(vals):
        return tuple(round(float(x), 3) for x in vals)

    lookup = {key([r[5], r[6], r[8], r[9]]): r for r in rows}
    check(len(lookup) == 34, "Ambiguous ST10 estimate/SE combinations")
    values, tails = [], {}
    for entry in fig_b:
        vector = [entry[x] for x in ("Enr_WEScod_comm", "se_Enr_WEScod_comm",
                                     "Enr_WEScod_rare", "se_Enr_WEScod_rare")]
        row = lookup[key(vector)]
        check(entry["Distribution"] == row[1], "Figure 2b trait class")
        for scope, pair, p in (("Common", vector[:2], row[7]), ("Rare", vector[2:], row[10])):
            values.append([row[0], scope, "Coding", *pair])
            tails[row[0], scope] = float(p)
    check(len(tails) == 68, "Unmatched Figure 2b rows")
    source = tsv(root/"reported.tsv", "trait scope group enrichment se_enrichment", values)
    result = run(a, root, "enrich", "from_reported", source, "--mode", "reported", "--counts", count_path)
    summary = read(result/"enrichment.tsv")
    check(len(summary) == 68, "Missing reported results")
    diff = []
    for x in summary:
        p = float(x["p_vs_one"])
        reported = tails[x["trait"], x["scope"]]
        check(math.isclose(p, reported, rel_tol=1e-8, abs_tol=1e-320), (x["trait"], p, reported))
        diff.append(abs(p-reported))
        f = coding_fraction(counts, x["scope"])
        check(math.isclose(float(x["share"]), float(x["enrichment"])*f, rel_tol=1e-12), x)
    means = {"All": statistics.mean(actual.values())}
    for scope in ("Common", "Rare"):
        means[scope] = statistics.mean(float(x["share"]) for x in summary if x["scope"] == scope)
    check([round(100*means[k], 1) for k in SCOPES] == [17.5, 16.9, 21.0], means)
    return {"traits": len(actual), "max_abs_Fig2a_ST10_enrichment_error": max_error,
            "Fig2b_ST10_p_values": len(diff), "max_abs_p_error": max(diff),
            "ST10_p_zero": sum(v == 0 for v in tails.values()), "mean_coding_shares": means,
            "ST2_counts": counts, "fraction_coding": {k: coding_fraction(counts,k) for k in SCOPES}}


def delta(a, root, counts, count_path):
    components = sorted(counts)
    x = [(i+1)/1000 for i in range(24)]
    covariance = [[(0.2 + int(i == j))*1e-7 for j in range(24)] for i in range(24)]
    table = tsv(root/"joint.tsv", "component variance", zip(components, x))
    cov = tsv(root/"cov.tsv", "component_1 component_2 covariance",
              [[i, j, covariance[l][m]] for l, i in enumerate(components) for m, j in enumerate(components)])
    out = run(a, root, "enrich", "joint", table, "--counts", count_path, "--covariance", cov)
    rows = read(out/"enrichment.tsv")
    check(len(rows) == 9, "Expected nine summaries")
    errors = []
    for row in rows:
        domain = [i for i,k in enumerate(components) if select(k,row["scope"])]
        target = [i for i in domain if components[i].endswith("_"+row["group"])]
        scale = sum(counts[components[i]] for i in domain)/sum(counts[components[i]] for i in target)

        def enrichment(values):
            return scale * sum(values[i] for i in target) / sum(values[i] for i in domain)

        check(math.isclose(float(row["enrichment"]), enrichment(x), rel_tol=1e-12), row)
        slopes = []
        for j in range(24):
            plus, minus = x.copy(), x.copy()
            plus[j] += 1e-7
            minus[j] -= 1e-7
            slopes.append((enrichment(plus)-enrichment(minus))/2e-7)
        se = math.sqrt(sum(slopes[l]*slopes[m]*covariance[l][m] for l in range(24) for m in range(24)))
        errors.append(abs(float(row["se_enrichment"])/se-1))
    check(max(errors) < 1e-7, errors)
    return {"synthetic_summaries": len(rows), "max_relative_delta_se_error": max(errors)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ["source","jar","java","out"]:
        p.add_argument("--"+k, type=lambda v: Path(v).absolute(), required=True)
    a = p.parse_args()
    check(not a.out.exists(), "Choose a new JSON file")
    result = {"jar_sha256": jar_sha(a.jar), "sources": SOURCE}
    counts, coding, noncoding, rows = tables()
    with tempfile.TemporaryDirectory(dir=a.source) as tmp:
        root = Path(tmp)
        count_path = tsv(root/"counts.tsv", "component n", counts.items())
        result["classification"] = classify(a, root, coding, noncoding)
        result["publication"] = publication(a, root, rows, counts, count_path)
        result["delta_method"] = delta(a, root, counts, count_path)
    check(jar_sha(a.jar) == result["jar_sha256"], "JAR changed")
    with a.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS. ST2 counts, ST9 categories, 34 genome-wide enrichments, 68 Wald tests and 9 delta SEs.")


if __name__ == "__main__":
    main()
