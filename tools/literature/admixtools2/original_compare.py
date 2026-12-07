"""Run the packaged original R algorithms and compare with a separate original call and the authors' vignette."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal
import hashlib
import html
import json
import os
from pathlib import Path
import re
import subprocess


METHODS = ("f2", "qpadm", "qpwave", "qpgraph", "find-graphs", "compare-graphs")


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def vignette_values(source, products):
    import csv
    content = (source / "docs/articles/admixtools.html").read_text(encoding="utf8")
    blocks = [html.unescape(re.sub("<[^>]*>", "", x)).strip()
              for x in re.findall(r"<pre\b[^>]*>(.*?)</pre>", content, re.S)]

    def output(command):
        block = blocks[blocks.index(command) + 1]
        return [line.split()[2:] for line in block.splitlines() if re.match(r"^##\s+\d+\s", line)]

    def rows(path):
        with path.open(encoding="utf8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    controls = []
    def compare(table, row, visible, source_indices, field_names):
        for i, field in zip(source_indices, field_names, strict=True):
            printed = visible[i]
            actual = Decimal(row[field])
            display = Decimal(printed)
            half_step = Decimal(10) ** display.as_tuple().exponent / 2
            if field in {"dof", "f4rank", "wt"} or printed == "0":
                half_step = Decimal(0)
            if abs(actual - display) > half_step:
                raise ValueError(f"{table}/{field} original {printed} versus {actual}")
            controls.append(dict(table=table, field=field, printed=printed, observed=float(actual)))

    weights = rows(products / "qpadm/weights.tsv")
    for r, v in zip(weights, output("results$weights"), strict=True):
        if (r["target"], r["left"]) != tuple(v[:2]):
            raise ValueError("The published source/target order changed")
        compare("weights", r, v, [2, 3, 4], ["weight", "se", "z"])
    rank = rows(products / "qpwave/rankdrop.tsv")
    for r, v in zip(rank, output("results$rankdrop"), strict=True):
        compare("rankdrop", r, v, range(4), ["f4rank", "dof", "chisq", "p"])
    drops = rows(products / "qpadm/popdrop.tsv")
    for r, v in zip(drops, output("results$popdrop"), strict=True):
        if v[0] != r["pat"]:
            raise ValueError("The published source-removal pattern changed")
        compare("popdrop", r, v, range(1, 6), ["wt", "dof", "chisq", "p", "f4rank"])
        if v[0] == "00":
            compare("popdrop", r, v, [6, 7], [w["left"] for w in weights])
    return {"source_html_sha256": sha(source / "docs/articles/admixtools.html"),
            "matched_at_published_precision": len(controls), "checks": controls}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "direct", "inputs", "genotypes", "jar", "rscript", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--jar-sha256", required=True)
    args = parser.parse_args()
    paths = {k: getattr(args, k).resolve(strict=True) for k in ("source", "direct", "inputs", "genotypes", "jar", "rscript")}
    if sha(paths["jar"]) != args.jar_sha256:
        raise ValueError("Packaged JAR identity does not match")
    out = args.out.resolve()
    out.mkdir()
    inputs = paths["inputs"]

    def run(method):
        data = ["--f2-rds", inputs / "blocks.rds", "--seed", "42", "--rscript", paths["rscript"]]
        if method == "f2":
            data = ["--geno-prefix", paths["genotypes"] / "allmap", "--populations", paths["direct"] / "f2/populations.txt",
                    "--blgsize", "0.05", "--maxmiss", "0", "--maxmem", "800", "--auto-only", "true",
                    "--remove-na", "true", "--rscript", paths["rscript"], "--seed", "42"]
        elif method in ("qpadm", "qpwave"):
            data += ["--left", inputs / "left.txt", "--right", inputs / "right.txt"]
            if method == "qpadm":
                data += ["--target", "Denisova.DG"]
        elif method == "qpgraph":
            data += ["--graph", inputs / "graph.rds", "--numstart", "10", "--return-fstats", "true"]
        elif method == "find-graphs":
            data += ["--replicates", "2", "--numadmix", "1", "--outpop", "Chimp.REF",
                     "--numgraphs", "3", "--stop-gen", "3", "--stop-gen2", "3"]
        else:
            data += ["--graph", inputs / "graph-1.rds", "--graph2", inputs / "graph-100.rds",
                     "--nboot", "20", "--numstart", "2"]
        cmd = ["java", "-XX:ActiveProcessorCount=2", "-Xmx1g", "-jar", paths["jar"], "admixtools2",
               method + "-original", *data, "--out", out / method]
        with (out / (method + ".log")).open("x") as log:
            subprocess.run(cmd, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)

    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(run, METHODS))
    stage = out / "numerical.json"
    subprocess.run([paths["rscript"], "--vanilla", Path(__file__).with_name("original_verify.R"),
                    paths["direct"], out, stage], env=env, check=True)
    summary = json.loads(stage.read_bytes())
    summary["jar_sha256"] = args.jar_sha256
    summary["seed"] = 42
    summary["allmap"] = {"source_markers": 621038, "source_individuals": 836,
                         "selected_populations": ["Basque", "French", "Han", "Yoruba"],
                         "selected_individuals": 99,
                         "member_sha256": {ext: sha(paths["genotypes"] / ("allmap." + ext)) for ext in ("geno", "snp", "ind")},
                         "parent_archive_sha256": "61db38489a59a683ada6de439525949b5d8b455cdec4830b7f6094bde925913b"}
    summary["published_vignette"] = vignette_values(paths["source"], out)
    summary["input_source_members"] = {n: sha(paths["source"] / "data" / n)
                                        for n in ("example_f2_blocks.rda", "example_graph.rda",
                                                  "example_opt.rda", "example_qpgraph_ref_results.rda")}
    with (out / "ORIGINAL-COMPARISON.json").open("x", encoding="utf8") as file:
        json.dump(summary, file, indent=2, allow_nan=False)
        file.write("\n")


if __name__ == "__main__":
    main()
