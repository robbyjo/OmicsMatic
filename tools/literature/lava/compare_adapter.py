"""Execute the packaged LAVA driver and independently compare it to captured original outputs."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    with path.open() as data:
        reader = csv.DictReader(data, delimiter="\t")
        return list(reader), reader.fieldnames


def compare_table(original, packaged):
    source, source_header = read(original)
    observed, observed_header = read(packaged)
    if source_header != observed_header or len(source) != len(observed):
        raise ValueError(f"output axes mismatch in {packaged}")
    missing = 0
    for i, (row, test) in enumerate(zip(source, observed), start=1):
        for name in source_header:
            if row[name] != test[name]:
                try:
                    equal_numeric = float(row[name]) == float(test[name])
                except ValueError:
                    equal_numeric = False
                if not equal_numeric:
                    raise ValueError(f"different output in {packaged.name}: row {i} column {name}")
            missing += row[name] == "NA"
    return {"rows": len(source), "columns": source_header, "elements_compared": len(source) * len(source_header),
            "missing_elements": missing, "direct_sha256": sha(original), "packaged_sha256": sha(packaged),
            "byte_identical": sha(original) == sha(packaged)}


def qualify(jar, wrapper, source, work):
    result = {}
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for mode in ("all", "screened", "univariate"):
        out = work / f"packaged-{mode}"
        cmd = ["java", "-XX:ActiveProcessorCount=1", "-Xmx512m", "-jar", str(jar), "lava",
               "--input-info", "vignettes/data/input.info.txt", "--ref-prefix", "vignettes/data/g1000_test",
               "--sample-overlap", "vignettes/data/sample.overlap.txt", "--loci", str(work / "selected.loci"),
               "--phenotypes", "depression,neuro,bmi", "--mode", mode, "--seed", "42",
               "--adaptive", "default", "--rscript", str(wrapper), "--out", str(out)]
        if mode == "screened":
            cmd += ["--univ-threshold", "1e-8"]
        with (work / f"packaged-{mode}.log").open("x") as log:
            subprocess.run(cmd, cwd=source, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
        direct = work / ("direct-screened" if mode == "screened" else "direct-all")
        results = out / "results"
        tables = {"univariate": compare_table(direct / "univariate.tsv", results / "univariate.tsv")}
        if mode != "univariate":
            tables["bivariate"] = compare_table(direct / "bivariate.tsv", results / "bivariate.tsv")
        else:
            rows, header = read(results / "bivariate.tsv")
            if rows or header != read(direct / "bivariate.tsv")[1]:
                raise ValueError("univariate-only mode returned bivariate statistics or a changed axis")
        statuses, _ = read(results / "loci.tsv")
        metas, axes = read(direct / "metadata.tsv")
        if [dict((col,row[col]) for col in axes) for row in statuses] != metas:
            raise ValueError("mismatched tested loci or effective SNP/PC counts")
        usize = Counter(x["locus"] for x in read(results / "univariate.tsv")[0])
        bsize = Counter(x["locus"] for x in read(results / "bivariate.tsv")[0])
        for row in statuses:
            id_ = row["locus"]
            expected_status = "no-bivariate-pairs" if mode == "screened" and id_ == "100" else "completed"
            if (row["status"],int(row["univariate_rows"]),int(row["bivariate_rows"])) != (expected_status,usize[id_],bsize[id_]):
                raise ValueError("mismatched counts or per-locus status")
        result[mode] = {"arguments":cmd, "status_rows":len(statuses),
                        "status_counts": dict(Counter(row["status"] for row in statuses)), "tables":tables}
    return {"tool": "LAVA", "version": "0.1.0", "commit": "6f993a3ca3a3708e6237bd2835449282ee65b901",
            "jar_sha256":sha(jar), "wrapper_sha256":sha(wrapper), "r_seed":42,
            "reference_sha256": sha(work/"ORIGINAL-INPUTS.json"),
            "direct_vignette_receipt_sha256":sha(work/"RELEASED-VIGNETTE.json"),
            "thread_counts":{"OMP":1,"OPENBLAS":1,"MKL":1}, "modes":result,
            "source_controls":"Release loci 100 and 266; actual summary statistics for depression, neuroticism and BMI; original PLINK LD reference and sample-overlap matrix."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","wrapper","source","work"):
        p.add_argument("--" + key, type=Path, required=True)
    a = p.parse_args()
    result = qualify(a.jar.resolve(),a.wrapper.resolve(),a.source.resolve(),a.work.resolve())
    (a.work / "ORIGINAL-VS-PACKAGED.json").write_text(json.dumps(result,indent=2) + "\n")
