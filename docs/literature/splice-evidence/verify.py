# SPDX-License-Identifier: GPL-3.0-or-later
"""R042 and R044 annotation review. Only temporary, deidentified score tables reach Java."""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal
from hashlib import sha256
from io import BytesIO, StringIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen
from xml.etree import ElementTree

from openpyxl import load_workbook


PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
REPO = ("https://raw.githubusercontent.com/ralf-tambets/EstBB-UKBB-metaanalysis/"
        "238fe6707894ed29215994c4413a0a67cc9cc64f/data/fine_mapping/")
FILES = {
    "R042": (PMC+"PMC13391353.1/PMC13391353.1.xml",
             "ba1393fe5055ea0deb5e730a85c8e5c3431ba05e192597c9df9c46fd0b9b6b0c"),
    "R044": (PMC+"PMC13489957.1/PMC13489957.1.xml",
             "e313f9700a9fe85b46bd91809e36d643ee9d5ad4b4b5d886aff1dfa8089c004a"),
    "supplement": (PMC+"PMC13391353.1/41586_2026_10532_MOESM3_ESM.xlsx",
                   "0cf5ad2f29f0281c0abc4383f7995e30b0be30c6ad3f14491c07a7ee9d84e60c"),
    "scores": (REPO+"low_MAF_cluster_leaders_spliceai_alphagenome_scores.tsv",
               "63e683662e6a47e577794f503214bfeef52902326765a72c5e94374d2e520d7f"),
    "vep": (REPO+"low_MAF_cluster_leaders_VEP_response.txt",
            "018e78e9b447828c455924617ab6ad2b25f07ad1fe050cd59e9ff57bf5cdd367"),
    "published": (REPO+"meta_EUR_low_MAF_splice_missense.tsv",
                  "1f7d4004b10ba46baacaa882c0100c3a6c4bd040c056f7a5f75d3e430deb223b"),
}
SCORES = [kind+"_score_"+tool+strand for tool in ("", "alphagenome_")
          for strand in ("plus", "minus") for kind in ("acceptor", "donor")]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fetch(key):
    url, digest = FILES[key]
    with urlopen(url, timeout=90) as f:
        data = f.read(12_000_000)
    require(sha256(data).hexdigest() == digest, f"Unexpected SHA-256 of {key}")
    return data


def source_rules():
    for key, snippets in {
        "R042": ["MAF < 1%", "donor or acceptor scores across both strands was greater than 0.1",
                 "91 variants", "271 putative missense", "172 putative splice-altering", "28 missense variants"],
        "R044": ["score <0.6", "in-frame alternative splice site gain was less than 0.4"],
    }.items():
        plain = " ".join("".join(ElementTree.fromstring(fetch(key)).itertext()).split())
        for check in snippets:
            require(check in plain, f"{key} article check: {check}")


def write(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def invoke(root, args, op, file, status=0):
    tag = op+str(status)
    cmd = [args.java.resolve(), "-Xmx192m", "-jar", args.jar.resolve(), "splice-evidence", op,
           "--input", file, "--out", tag, "--no-config", "--no-log"]
    p = subprocess.run(cmd, cwd=root, capture_output=True, text=True, errors="replace", timeout=120)
    dest = root/tag
    require(p.returncode == status, f"{tag} returned {p.returncode}\n{p.stdout}\n{p.stderr}")
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == status, "status mismatch")
    if status:
        marker = {2: "FAIL2", 3: "SKIP3"}[status]
        require(marker in p.stderr and marker in (dest/"WARNINGS.md").read_text(encoding="utf8"), "diagnostics")
        require(not list(dest.glob("*.tsv")), "partial result")
        return
    with (dest/"evidence.tsv").open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with (dest/"summary.tsv").open(encoding="utf8", newline="") as f:
        summary = {r["metric"]: int(r["count"]) for r in csv.DictReader(f, delimiter="\t")}
    return rows, summary


def check_rare(root, args):
    # Join exactly on the authors' keys. Hand off only surrogate IDs, MAF,
    # consequence categories and supplied numbers. No decoding of allele IDs.
    consequences = defaultdict(set)
    for row in csv.DictReader(StringIO(fetch("vep").decode("utf8")), delimiter="\t"):
        consequences[row["#Uploaded_variation"]].update(row["Consequence"].split(","))
    labels = list(csv.DictReader(StringIO(fetch("published").decode("utf8")), delimiter="\t"))
    expected = {row["variant"] for row in labels}
    missense = {row["variant"] for row in labels if row["is_missense"] == "TRUE"}
    splice = {row["variant"] for row in labels if row["is_splice"] == "TRUE"}
    require(len(expected) == len(labels) == 91 and (len(missense), len(splice)) == (66, 33), "published labels")
    aliases = {}
    inputs = [["variant_id", "maf", "is_snp", "vep", *SCORES]]
    independent = [set(), set()]
    positive = set()
    for row in csv.DictReader(StringIO(fetch("scores").decode("utf8")), delimiter="\t"):
        key = row["snp_alternate"]
        code = aliases.setdefault(key, str(len(aliases)))
        terms = ",".join(sorted(consequences.get(key, ()))) or "NA"
        # No explicit SNP class in this score export. Keep the type unknown.
        inputs.append([code, row["maf"], "NA", terms, *(row[k] for k in SCORES)])
        for pos, name in enumerate(SCORES):
            if row[name] != "NA":
                score = Decimal(row[name])
                if abs(score) > Decimal("0.1"):
                    independent[pos//4].add(key)
                if score > Decimal("0.1"):
                    positive.add(key)
    require(len(aliases) == 480 and len(inputs) == 554, "lead denominator")
    require(len(set(aliases) & set(consequences)) == 474, "VEP exact match denominator")
    write(root/"leads.tsv", inputs)
    rows, summary = invoke(root, args, "rare", "leads.tsv")
    require(len(rows) == summary["in_range"] == len(aliases), "rare variant count")
    reverse = {v: k for k, v in aliases.items()}

    def flagged(column):
        return {reverse[r["variant_id"]] for r in rows if r[column] == "YES"}

    require(flagged("missense") == missense and flagged("splice") == splice, "per-variant paper comparison")
    require(flagged("spliceai_hit") == independent[0] and flagged("alphagenome_hit") == independent[1],
            "per-predictor comparison")
    require(flagged("missense") | flagged("splice") == expected, "selection agreement before region-only flag")
    extra = flagged("annotation_union") - expected
    require(len(extra) == 1 and extra <= flagged("splice_region"), "literal VEP region difference")
    require(summary["annotation_union"] == 92 and len(positive) == summary["positive_only_splice"] == 30,
            "score interpretation")
    require(flagged("positive_only_hit") == positive and summary["qualification_unknown"] == 480,
            "signed score sensitivity or eligibility")
    require(not flagged("qualifies") and summary["unknown_snp"] == 480, "type uncertainty")
    return dict(counts=summary, exact_vep_matches=474, published_missense_or_splice=91,
                exact_published_label_set_match=True, additional_literal_splice_region=1,
                note="SNP type unavailable. Label-set match compares missense or score hit before SNP and region rules.")


def check_supplement(root, args):
    wb = load_workbook(BytesIO(fetch("supplement")), data_only=True, read_only=True)
    aliases, mi, sp, sets = {}, set(), set(), set()
    try:
        it = iter(wb["Table S4"].values)
        header = next(it)
        with (root/"labels.tsv").open("w", encoding="utf8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["variant_id", "pip", "is_missense", "is_splice"])
            for values in it:
                if not values or values[0] is None:
                    continue
                r = dict(zip(header, values))
                code = aliases.setdefault(r["variant"], str(len(aliases)))
                require(r["pip"] > 0.8, "S4 PIP")
                sets.add(r["cs_id"])
                if r["is_missense"] is True:
                    mi.add(code)
                if r["is_splice"] is True:
                    sp.add(code)
                writer.writerow([code, r["pip"], r["is_missense"], r["is_splice"]])
        table = iter(wb["Table S6"].values)
        next(table)
        low = [v for v in table if v and v[0] is not None]
        require(len({r[0] for r in low}) == len(low) == 91, "S6 denominator")
        require([sum(r[i] is True for r in low) for i in (1, 2)] == [66, 33], "S6 positive flags")
    finally:
        wb.close()
    rows, summary = invoke(root, args, "published", "labels.tsv")
    require(summary["rows"] == 33085 and len(rows) == len(aliases) == 3000, "S4 denominators")
    require((len(mi), len(sp), len(mi & sp)) == (271, 172, 28), "S4 annotated variants")
    require({r["variant_id"] for r in rows if r["splice"] == "YES"} == sp and
            {r["variant_id"] for r in rows if r["missense"] == "YES"} == mi, "S4 per-variant agreement")
    return dict(s4=summary, s6_positive_labels=dict(variants=91, missense=66, splice=33),
                s4_distinct_cs_id=len(sets), article_credible_sets=31392,
                note="Reported S4 labels only. Distinct cs_id count differs from the article credible-set count.")


def check_controls(root, args):
    write(root/"events.tsv", [
        ["variant_id", "event_id", "loss_type", "loss_score", "nearby_in_frame", "gain_score", "rescue_delta"],
        ["x", "1", "donor", "0.6", "yes", "0.2", "NA"],
        ["x", "2", "acceptor", "0.6", "yes", "0.20001", "NA"],
        ["y", "1", "donor", "0.59999", "no", "NA", "NA"],
        ["z", "1", "donor", "0.6", "yes", "1", "NA"],
        ["z", "2", "acceptor", "0.6", "yes", "1", "-0.4"],
        ["m", "1", "other", "NA", "NA", "NA", "NA"],
        ["n", "1", "acceptor", "NA", "no", "NA", "NA"],
    ])
    events, summary = invoke(root, args, "pangolin", "events.tsv")
    require([r["excluded"] for r in events] == ["NO", "YES", "YES", "UNKNOWN", "YES", "NA", "UNKNOWN"],
            "Pangolin boundaries")
    write(root/"fine.tsv", [
        ["variant_id", "pip", "vep", *SCORES],
        ["a", "0.80", "missense_variant", *([0.5]*8)],
        ["b", "0.81", "splice_region_variant", *([0.1]*8)],
        ["c", "0.95", "other", *([0]*7), -0.10001],
        ["d", "0.98", "other", *([0]*7), "NA"],
    ])
    rows, _ = invoke(root, args, "fine-map", "fine.tsv")
    require([r["selected"] for r in rows] == ["NO", "NO", "YES", "UNKNOWN"], "fine-map boundaries")
    invoke(root, args, "rare", "missing.tsv", 3)
    invoke(root, args, "rare", "events.tsv", 2)
    return dict(pangolin_synthetic=summary, fine_map_synthetic=len(rows), invalid=2, missing=3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out requires a new file")
    source_rules()
    with TemporaryDirectory(dir=args.source) as folder:
        root = Path(folder)
        report = dict(controls=check_controls(root, args), rare=check_rare(root, args),
                      supplement=check_supplement(root, args))
    report.update(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(),
                  upstream_sha256={key: value[1] for key, value in FILES.items()})
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
