"""Compare the packaged P181 operation with published pairs and the original scoring function."""
import argparse
import csv
from decimal import Decimal
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import openpyxl
import pandas as pd

from archive_references import CASES

ZERO = Decimal(0)
THRESHOLD = Decimal("0.01")
Q_COLS = ["tissue", "phenotype_id", "cs_id", "variant_id", "pip"]
F_COLS = ["trait", "region", "cs", "chromosome", "position", "allele1", "allele2", "cs_specific_prob"]


def checksum(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def tables(work):
    details = {}
    for trait, lead in CASES.items():
        region = json.loads((work / (trait + "-region.json")).read_bytes())
        window, = region["region_summary"]
        susie, = [s for s in window["credible_sets"] if s["type"] == "susie"]
        match, = [s for s in susie["lead_variants"] if s["id"] == lead]
        if match["low_purity"] != 0:
            raise ValueError("Unexpected low-purity lead")
        chrom, lo, hi = window["region_id"].split(":")
        members = json.loads((work / (trait + "-members.json")).read_bytes(), parse_float=Decimal)
        present = {m["variant"].removeprefix("chr").replace("_", ":"): Decimal(m["cs_prob"])
                   for m in members if m["cs_prob"] is not None}
        details[trait] = dict(region=f"chr{chrom}:{lo}-{hi}", cs=match["cs"], lead=lead, members=present)
    return details


def published(work, cases):
    book = openpyxl.load_workbook(work / "mmc4.xlsx", read_only=True, data_only=True)
    rows = book["Table S3"].values
    required = ["tissue", "gene_id", "modality", "phenotype_id", "finngen_trait", "finngen_region",
                "cs_overlap", "clpp", "clpa", "top_shared_variant"]
    if list(next(rows)) != required:
        raise ValueError("Table S3 columns changed")
    pairs, total, passing, boundary, single = set(), 0, 0, 0, 0
    expected, xqtls = {}, []
    examined = {trait: 0 for trait in cases}
    for i, (tissue, gene, modality, phenotype, trait, region, n, clpp, clpa, variant) in enumerate(rows, 2):
        total += 1
        published_score = Decimal(str(clpp))
        count = int(n)
        passing += published_score > THRESHOLD
        boundary += published_score == THRESHOLD
        single += count == 1
        if published_score > THRESHOLD:
            pairs.add((gene, trait))
        case = cases.get(trait)
        if count != 1 or not case or region != case["region"] or variant != case["lead"]:
            continue
        examined[trait] += 1
        probability = case["members"][variant]
        # Six significant figures on this release's regional webpage.
        half_unit = Decimal(5).scaleb(probability.adjusted() - 6)
        minimum = Decimal(str(clpa))
        if minimum >= probability - half_unit:
            continue  # The smaller posterior could be FinnGen's; the xQTL posterior is unidentified.
        key = "S3-" + str(i)
        expected[key] = (trait, published_score, minimum * half_unit + Decimal("5e-15"))
        xqtls.append([tissue, modality + ":" + phenotype, key, "chr" + variant.replace(":", "_") + "_b38", minimum])
    book.close()
    return dict(rows=total, above_strict_threshold=passing, exactly_threshold=boundary, singleton_overlaps=single,
                gene_trait_pairs=len(pairs)), examined, expected, xqtls


def write_table(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        w.writerows(rows)


def run_native(work, java, jar, xqtl, finngen):
    x, f = work / "xqtl.tsv", work / "finngen.tsv"
    write_table(x, Q_COLS, xqtl)
    write_table(f, F_COLS, finngen)
    cmd = [str(java), "-jar", str(jar), "coloc-clpp", "--xqtl", str(x), "--finngen", str(f), "--no-config", "--no-log"]
    completed = subprocess.run(cmd, encoding="utf-8", capture_output=True, check=True)
    return list(csv.DictReader(io.StringIO(completed.stdout), delimiter="\t"))


def qualification(work, receipt, java, jar):
    src = json.loads(receipt.read_bytes())["sources"]
    for r in src:
        if not r["full_readback"] or checksum(work / r["name"]) != r["sha256"]:
            raise ValueError("Original source differs: " + r["name"])
    cases = tables(work)
    total, examined, expected, xqtls = published(work, cases)
    finngen = [[trait, v["region"], v["cs"], *variant.split(":"), pip]
               for trait, v in cases.items() for variant, pip in v["members"].items()]
    with TemporaryDirectory(dir=work) as tmp:
        tmp = Path(tmp)
        values = run_native(tmp, java, jar, xqtls, finngen)
        if len(values) != len(expected) or {r["qtl_cs_id"] for r in values} != set(expected):
            raise ValueError("Missing or unexpected published comparison")
        validated = {trait: [] for trait in cases}
        for r in values:
            trait, reported, tolerance = expected[r["qtl_cs_id"]]
            actual = Decimal(r["clpp"])
            if (r["finngen_trait"] != trait or int(r["cs_overlap"]) != 1 or abs(actual-reported) > tolerance
                    or (r["passes_clpp_0_01"] == "true") != (reported > THRESHOLD)):
                raise ValueError("Published pair discrepancy: " + str(r))
            validated[trait].append(dict(worksheet_row=int(r["qtl_cs_id"][3:]), paper_clpp=str(reported),
                                         native_clpp=str(actual), absolute_tolerance=str(tolerance)))
        # A numerical control using every non-null member of each selected publicly displayed set on both sides.
        controls = [[trait, "same released posterior vector", "control", "chr" + variant.replace(":", "_") + "_b38", pip]
                    for trait, v in cases.items() for variant, pip in v["members"].items()]
        numeric = run_native(tmp, java, jar, controls, finngen)
        spec = importlib.util.spec_from_file_location("p181_original_compute", work / "compute_finngen_coloc.py")
        original = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(original)
        q = pd.DataFrame(controls, columns=Q_COLS).rename(columns={"cs_id": "qtl_cs_id", "pip":"qtl_pip"})
        q["variant_key"] = original.normalize_qtl_variant(q["variant_id"])
        q["phenotype_class"] = original.phenotype_class(q["phenotype_id"])
        q["qtl_pip"] = q["qtl_pip"].astype(float)
        f = pd.DataFrame(finngen, columns=F_COLS)
        f["variant_key"] = original.normalize_finngen_variant(f)
        f = f.rename(columns={"cs":"finngen_cs","region":"finngen_region","trait":"finngen_trait","cs_specific_prob":"finngen_prob"})
        f["finngen_prob"] = f["finngen_prob"].astype(float)
        labels = ["finngen_trait","finngen_region","finngen_cs"]
        annotations = f[labels].drop_duplicates().copy()
        for col in original.COLOC_COLUMNS:
            if col.startswith(("finngen_cs_", "finngen_lead_", "finngen_low_purity", "finngen_good_cs")) and col != "finngen_cs_size":
                annotations[col] = None  # Optional annotation columns have no role in the score.
        upstream = original.compute_coloc(q, f, annotations, *original.compute_qtl_metadata(q))
        by_trait = {r["tissue"]:r for r in numeric}
        if len(numeric) != len(cases) or len(upstream) != len(cases):
            raise ValueError("Unexpected number of original control pairs")
        audit = {}
        for row in upstream.itertuples():
            native = by_trait[row.tissue]
            value = Decimal(native["clpp"])
            if int(native["cs_overlap"]) != row.cs_overlap or abs(float(value) - row.clpp) > 1e-14:
                raise ValueError("Original per-variant sum differs")
            audit[row.tissue] = dict(members=int(row.cs_overlap), native_clpp=str(value), original_clpp=float(row.clpp))
    return dict(article_doi="10.1016/j.ajhg.2026.06.005", jar_sha256=checksum(jar),
                reference_receipt_sha256=checksum(receipt), whole_table_S3=total,
                original_source_controls=audit, control_design="The two inputs were the same released posterior vector at each locus. These are arithmetic controls.",
                study_comparisons={k:dict(lead=cases[k]["lead"], region=cases[k]["region"],
                                         published_one_shared_lead=examined[k], qualified_rows=sorted(v,key=lambda r:r["worksheet_row"]))
                                   for k,v in validated.items()},
                study_design="For one shared variant, published CLPA equals the smaller of the two PIPs. When the reported CLPA was below the lower rounding bound of the independently retrieved FinnGen PIP, CLPA identified the xQTL PIP. Published CLPP was held out for comparison. Rows with unidentified xQTL PIPs were excluded. The table omits original xQTL set IDs; worksheet rows label these comparisons.",
                scope="The complete original per-variant GTEx xQTL fine-mapping table was not found in the authors' deposits. Multi-variant study pairs remain unreproduced.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("work","references","java","jar","out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    product = qualification(args.work.resolve(), args.references.resolve(), args.java.resolve(), args.jar.resolve())
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(product, stream, indent=2)
        stream.write("\n")
