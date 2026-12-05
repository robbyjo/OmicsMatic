"""Run native CELLECT on the 22 KOBS autosomes and verify each against Snakemake's original thin tables."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess

from native_compare import bim_axis, compare, digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("annotate", "compare"))
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--jar-sha256", required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--specificity", type=Path, required=True)
    parser.add_argument("--native", type=Path, required=True, help="working directory for all 22 native results")
    parser.add_argument("--original", type=Path, help="original Snakemake precomputation directory")
    parser.add_argument("--study-prefix", default="KOBS")
    parser.add_argument("--out", type=Path, help="new JSON path for comparison statistics")
    parser.add_argument("--chrom", type=int, action="append", choices=range(1, 23),
                        help="compare an available chromosome; repeat for a subset (default: all chromosomes)")
    parser.add_argument("--workers", type=int, choices=(1, 2), default=1)
    opts = parser.parse_args()
    if digest(opts.jar) != opts.jar_sha256:
        raise ValueError("JAR SHA-256 differs from the qualified package.")
    chromosomes = sorted(set(opts.chrom)) if opts.chrom else list(range(1, 23))
    if opts.phase == "annotate":
        if opts.chrom:
            parser.error("--chrom selects a subset of the comparisons; annotate generates all 22 chromosomes.")
        opts.native.mkdir(exist_ok=False)

        def annotate(chrom):
            cmd = ["java", "-Xmx2g", "-XX:ActiveProcessorCount=1", "-jar", str(opts.jar), "cellect", "annotate",
                   "--backend", "native", "--specificity", str(opts.specificity), "--reference", str(opts.reference),
                   "--chrom", str(chrom), "--window-kb", "100", "--out", str(opts.native / str(chrom))]
            with (opts.native / f"{chrom}.log").open("x") as log:
                subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)

        with ThreadPoolExecutor(max_workers=opts.workers) as executor:
            list(executor.map(annotate, chromosomes))
        return
    if opts.original is None or opts.out is None:
        parser.error("compare requires --original and --out")

    def verify(chrom):
        results = opts.native / str(chrom) / "results"
        tag = opts.study_prefix
        combined = opts.original / tag / f"{tag}.COMBINED_ANNOT.{chrom}.annot.gz"
        control = opts.original / "control.all_genes_in_dataset" / f"all_genes_in_{tag}.{chrom}.annot.gz"
        checks = {key: compare(source, results / (key + ".tsv.gz"), key)
                  for key, source in (("annotation", combined), ("control", control))}
        bim = opts.reference / "data/ldsc/1000G_EUR_Phase3_plink" / f"1000G.EUR.QC.{chrom}.bim"
        n = bim_axis(bim, results / "variants.tsv.gz")
        passed = all(r["passed"] and r["rows"] == n for r in checks.values())
        return {"chromosome": chrom, "bim_rows_checked": n, "bim_sha256": digest(bim), "checks": checks,
                "passed": passed}

    with ThreadPoolExecutor(max_workers=opts.workers) as executor:
        rows = list(executor.map(verify, chromosomes))
    record = {"jar_sha256": opts.jar_sha256, "window_kb": 100, "chromosomes": rows,
              "bim_rows": sum(r["bim_rows_checked"] for r in rows), "passed": all(r["passed"] for r in rows)}
    with opts.out.open("x", encoding="utf8") as target:
        json.dump(record, target, indent=2)
        target.write("\n")
    if not record["passed"]:
        raise SystemExit("Comparison failed; inspect the individual chromosome checks.")


if __name__ == "__main__":
    main()
