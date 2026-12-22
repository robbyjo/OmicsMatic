#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check R042 lactate colocalization against the full Open Targets 25.09 GWAS release."""

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, getcontext
import json
import os
from pathlib import Path
import subprocess
import sys

from prepare import check, MANIFEST, sha, verify


getcontext().prec = 100
FOCAL = {
    "GP6": "Lactate_chr19:54028085-56027610_L1",
    "GRK5": "Lactate_chr10:118251144-120250562_L1",
    "ZFPM2": "Lactate_chr8:104569460-106569208_L1",
}
PUBLISHED = {
    "GCST90101810": ("GP6", "34581777", "Platelet reactivity in response to CRP-XL", "0.15"),
    "GCST90101811": ("GRK5", "34581777", "Platelet reactivity in response to PAR-1", "0.99"),
    "GCST010601": ("GRK5", "32649856", "Thrombin-induced platelet aggregation", "0.99"),
}


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(path, names, data):
    with path.open("x", encoding="utf-8", newline="") as f:
        output = csv.writer(f, delimiter="\t", lineterminator="\n")
        output.writerow(names.split())
        output.writerows(data)


def independent(db, folder, metabolic, ids, ot, index):
    # Read the original files again. Use SQL membership filters and Python extraction,
    # then have base R match alleles and recompute each score independently of Java.
    allowed = {r[0] for r in db.execute("SELECT cs_id FROM read_csv(?, header=true, delim='\\t')",
                                        [str(ids)]).fetchall()}
    check(len(allowed) == 116467, "Check non-overlapping set IDs")
    columns = ",".join("alpha" + str(i) for i in range(1, 11))
    left = []
    for cs, variant, pip, component, *weights in db.execute(
            f"SELECT cs_id,variant,pip,cs_index,{columns} FROM read_parquet(?) WHERE molecular_trait_id='Lactate'",
            [str(metabolic)]).fetchall():
        if cs in allowed:
            left.append(("Lactate", cs, variant, pip, weights[int(component[1:]) - 1]))
    check(len(left) == 6424 and len({r[1] for r in left}) == 108, "Lactate selection changed")
    left.sort()
    write(folder / "left.tsv", "trait cs_id variant pip alpha", left)
    wanted = {r[2] for r in left}
    right = []
    counts = Counter()
    for part in sorted(ot.glob("*.parquet")):
        result = db.execute("SELECT studyType, count(*) FROM read_parquet(?) GROUP BY studyType", [str(part)])
        counts.update(dict(result.fetchall()))
        subset = db.execute("""
            SELECT studyId,studyLocusId,finemappingMethod,variantId,locus
            FROM read_parquet(?) WHERE studyType='gwas'
            AND list_has_any(list_transform(locus, item -> item.variantId), ?)
        """, [str(part), list(wanted)])
        while batch := subset.fetchmany(300):
            for study, signal, method, lead, members in batch:
                for m in members:
                    if m["variantId"] in wanted:
                        right.append((study, signal, method, lead, m["variantId"], m["posteriorProbability"],
                                      str(m["is95CredibleSet"]).lower(), str(m["is99CredibleSet"]).lower()))
    check(sum(counts.values()) == 2862043, "Check full release row count")
    right.sort()
    write(folder / "right.tsv", "study_id study_locus_id method lead variant posterior in95 in99", right)
    labels = db.execute("""
        SELECT studyId,traitFromSource,pubmedId FROM read_parquet(?)
        WHERE studyType='gwas' AND studyId IN (SELECT unnest(?))
    """, [str(index), list({r[0] for r in right})]).fetchall()
    return left, right, labels, counts


def validate_tables(dest, left, right, labels):
    # Compare the per-variant terms in addition to the final sums checked by R.
    origin = defaultdict(list)
    signals = defaultdict(list)
    for _, cs, variant, pip, alpha in left:
        origin[variant].append((cs, Decimal(str(pip)), Decimal(str(alpha))))
        signals[cs].append(pip)
    terms = {}
    for study, signal, _, _, variant, prob, p95, p99 in right:
        for cs, pip, alpha in origin[variant]:
            terms[cs, study, signal, variant] = (pip, alpha, Decimal(str(prob)), p95, p99)
    n = len(terms)
    for row in rows(dest / "contributions.tsv"):
        key = tuple(row[k] for k in ("cs_id", "study_id", "study_locus_id", "variant"))
        pip, alpha, post, p95, p99 = terms.pop(key)
        check((row["in95"], row["in99"]) == (p95, p99), "Check coverage masks")
        check([Decimal(row[k]) for k in ("pip", "alpha", "posterior")] == [pip, alpha, post],
              "Check source probabilities")
        for k, p in (("product", pip), ("alpha_product", alpha)):
            check(Decimal(row[k]) == p * post, f"Check individual term {k}")
    check(not terms, "Omitted variant term")
    data = list(rows(dest / "pairs.tsv"))
    check(len(data) > 0 and sum(int(x["shared"]) for x in data) == n, "Check shared counts")
    totals = Counter(x["cs_id"] for x in data)
    passing = Counter(x["cs_id"] for x in data if x["passes"] == "true")
    for row in rows(dest / "signals.tsv"):
        cs = row["cs_id"]
        values = signals.pop(cs)
        check(len(values) == int(row["members"]) and max(values) == float(row["max_pip"])
              and totals[cs] == int(row["pairs"]) and passing[cs] == int(row["passing"]), "Check signal summary")
    check(not signals, "Omitted signal summary")
    label_rows = list(rows(dest / "studies.tsv"))
    index = {r["study_id"]: (r["trait_from_source"], r["pmid"]) for r in label_rows}
    check(len(index) == len(label_rows) == len(labels) and index == {
        sid: (trait if trait is not None else "NA", str(pmid) if pmid is not None else "NA")
        for sid, trait, pmid in labels}, "Check study labels")
    paper = {}
    for sid, (gene, pmid, trait, reported) in PUBLISHED.items():
        check(index[sid] == (trait, pmid), f"Wrong endpoint for {sid}")
        matches = [r for r in data if r["cs_id"] == FOCAL[gene] and r["study_id"] == sid]
        check(len(matches) == 1, f"Inspect matching study loci for {sid}")
        item = matches[0]
        same = round(Decimal(item["clpp"]), 2) == Decimal(reported)
        paper[sid] = dict(gene=gene, trait=trait, pmid=pmid, reported=reported,
                          rounded_agreement=same, result=item)
        check(same == (gene == "GRK5"), f"Review published comparison for {sid}")
    return dict(pairs=len(data), contributions=n, passing=sum(passing.values()),
                changed_calls=sum(x["passes"] != x["alpha_passes"] for x in data),
                studies=len(index), paper=paper, focal={g: dict(pairs=totals[cs], passing=passing[cs])
                                                        for g, cs in FOCAL.items()})


def run(args):
    import duckdb
    entries = verify(args.sources)
    met, = args.sources.glob("UKBB_EUR*.parquet")
    index, = args.sources.glob("part-*.parquet")
    ids = args.sources / "non-overlapping_cs_list.tsv.gz"
    ot = args.sources / "credible_set"
    ref = Path(__file__).with_name("verify.R")
    dest = args.out / "results"
    args.out.mkdir(parents=True)
    jar_hash = sha(args.jar)
    with duckdb.connect(config={"threads": "2", "memory_limit": "3GB",
                                "temp_directory": str(args.out / "spill")}) as db:
        left, right, labels, counts = independent(db, args.out, met, ids, ot, index)
    command = [args.java, "-Xmx6g", "-jar", args.jar, "coloc-clpp", "metabolic",
               "--metabolic", met, "--sets", ids, "--open-targets", ot, "--study-index", index,
               "--trait", "Lactate", "--out", dest, "--no-config", "--no-log"]
    print("Checking Java results with a 6 GiB heap limit", flush=True)
    subprocess.run(command, check=True)
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    warning = (dest / "WARNINGS.md").read_text(encoding="utf-8")
    check(status["exit_code"] == 0 and "PARTIAL" not in warning and "marginal PIP" in warning,
          "Inspect analysis-status.json and WARNINGS.md")
    pins = list(rows(dest / "sources.tsv"))
    check(len(pins) == len(entries) and {p["file"]: (p["bytes"], p["sha256"]) for p in pins} == {
        Path(p["file"]).name: (p["bytes"], p["sha256"]) for p in entries}, "Check Java input hashes")
    print("Recomputing scores in base R", flush=True)
    r = subprocess.check_output([args.rscript, "--vanilla", ref, args.out / "left.tsv",
                                 args.out / "right.tsv", dest], text=True, env=dict(os.environ, LC_ALL="C", LANG="C"))
    print("Checking per-variant contributions", flush=True)
    checks = validate_tables(dest, left, right, labels)
    check(jar_hash == sha(args.jar), "JAR changed during verification")
    report = dict(jar_sha256=jar_hash, reference_sha256=sha(ref), verifier_sha256=sha(Path(__file__)),
                  prepare_sha256=sha(ref.with_name("prepare.py")), manifest_sha256=sha(MANIFEST),
                  r_version=r.strip(), duckdb_version=duckdb.__version__, checks=checks,
                  files=len(pins), sets=len({x[1] for x in left}), memberships=len(left),
                  release_rows=counts, source_tables={p.name: sha(p) for p in args.out.glob("*.tsv")},
                  outputs={p.name: sha(p) for p in dest.glob("*.tsv")})
    with (args.out / "comparison.json").open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print("Verified", checks["pairs"], "pairs. WARNING GP6 differs from the paper. See comparison.json.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("--jar", "--sources", "--out"):
        parser.add_argument(flag, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    try:
        run(args)
    except (ModuleNotFoundError, FileNotFoundError) as exc:
        print("SKIP3", exc, "Provide Python DuckDB, Rscript, Java and the verified sources.", file=sys.stderr)
        return 3
    except subprocess.CalledProcessError as exc:
        if exc.returncode == 3:
            print("SKIP3", exc, "Check the executable JAR and dependencies.", file=sys.stderr)
            return 3
        print("FAIL2", exc, "Review command diagnostics and retry with a new --out.", file=sys.stderr)
        return 2
    except Exception as exc:
        print("FAIL2", exc, "Check inputs and comparison tables. Choose a new --out.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
