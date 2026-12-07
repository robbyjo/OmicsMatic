"""Audit four original regional GSA models and the corresponding independent MAGMA tests."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from study_tables import SELECT, tsv


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter="\t")


def main(args):
    datasets = sorted(args.fits.iterdir())
    tests = {(x["trait"], x["set"]): x for x in read(args.magma)}
    published = {(r["trait"], r["set"], r["report"]): r for r in read(args.published) if r["collection"] == "GO-SynGO"}
    rows = []
    summaries = {}
    inputs = {}
    for folder in datasets:
        trait = folder.name
        provenance = json.loads((args.data / (trait + ".json")).read_text())
        inputs[trait] = provenance
        full_params = json.loads((folder / "full.json").read_bytes())
        results = list(read(folder / "full.go_test_enrich.csv"))
        pruned = sum(1 for row in read(folder / "full.snps.csv") if float(row["weights"] or 0) > 0)
        observed = sum(1 for row in read(folder / "full.snps.csv") if row["zvec"] and math.isfinite(float(row["zvec"])))
        fraction = {r["GO"]:r for r in results}
        counts = sum(1 for row in read(folder / "base.snps.csv"))
        if counts != sum(1 for row in read(folder / "full.snps.csv")) or not (0 < pruned <= observed <= counts):
            raise ValueError("Invalid fit cardinality: " + trait)
        for r in results:
            key = (trait, r["GO"])
            if key not in tests:
                continue
            m = tests[key]
            item = dict(trait=trait, collection="GOA-regional", set=r["GO"], ngenes=int(float(r["NGENES"])),
                        enrich=r["enrich"], mixer_aic=r["loglike_aic"], magma_p=m["p"], tested_sets=m["tested_sets"],
                        h2=r["h2"], base_h2=r["h2_base"], se_h2=r["se_h2"], se_enrich=r["se_enrich"],
                        loglike_diff=r["loglike_diff"], loglike_df=r["loglike_df"], snps=r["snps"],
                        paper_exploratory_enrich=published.get(key + ("exploratory",), {}).get("enrich", ""),
                        paper_conservative_enrich=published.get(key + ("conservative",), {}).get("enrich", ""),
                        paper_conservative_magma_p=published.get(key + ("conservative",), {}).get("magma_p", ""))
            if not math.isclose(float(item["mixer_aic"]), 2 * (float(item["loglike_diff"]) - float(item["loglike_df"])), abs_tol=1e-8):
                raise ValueError("ΔAIC mismatch")
            coding = fraction["coding_genes"]
            ratio = (float(item["h2"])/float(coding["h2"])) / (float(item["base_h2"])/float(coding["h2_base"]))
            if not math.isclose(ratio, float(item["enrich"]), rel_tol=4e-6):
                raise ValueError("Coding-normalized heritability does not match enrichment")
            rows.append(item)
        summar = {"regional_reference_snps": counts, "alignable_observed_z": observed, "positive_weight_snps": pruned,
                  "raw_enrichment_rows": len(results), "native_annotation_parameters": len(full_params["params"]["annonames"]),
                  "fitted_gene_parameters": len(full_params["params"]["genenames"]),
                  "regional_source_snps": sum(provenance["published"]["variants_by_chromosome"][s] for s in ("21", "22"))}
        for stage in ("base", "full"):
            rec = json.loads((folder / (stage + ".stages.json")).read_text())[stage]
            summar[stage + "_wall_seconds"] = rec["seconds"]
            summar[stage + "_output_sha256"] = hashlib.sha256((folder / (stage + ".json")).read_bytes()).hexdigest()
        summaries[trait] = summar
    if len(rows) != 12 or len(tests) != 12:
        raise ValueError("Expected three groups each for four factors")
    args.out.mkdir(exist_ok=True, parents=True)
    tsv(args.out / "STUDY-REGIONAL-GO.tsv", rows, list(rows[0]))
    tsv(args.out / "STUDY-REGIONAL-SELECT-INPUT.tsv", rows, SELECT)
    (args.out / "STUDY-REGIONAL.json").write_text(json.dumps({"status": "PASS", "traits": summaries,
        "comparison": "Original v2.1.1 disease factors on chr21/22 with independent March 2023 GOA. Published folds in the TSV use the genome-wide study collection and different variant coverage.",
        "unweighted_rows": len(rows), "positive_aic": sum(float(r["mixer_aic"]) > 0 for r in rows),
        "magma_prefilter": sum(float(r["magma_p"]) < .05/int(r["tested_sets"]) for r in rows)}, indent=2) + "\n")
    (args.out / "STUDY-FACTORS.json").write_text(json.dumps(inputs, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("fits", "data", "magma", "published", "out"):
        p.add_argument("--" + arg, type=Path, required=True)
    main(p.parse_args())
