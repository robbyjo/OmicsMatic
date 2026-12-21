#!/usr/bin/env python3
"""Full GSE216738 public expression control. Python 3.11+, JDK 17+, base R."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHA = "23d512d588f2c96a7053ca086fad3e437d6380c5cef52445d91d1b93f8a70811"


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify(a, tmp):
    def run(*cmd):
        return subprocess.run(cmd, cwd=tmp, check=True, text=True, stdout=subprocess.PIPE).stdout

    def compare(stage):
        output = run(a.rscript, "--vanilla", HERE/"verify.R", stage, a.matrix)
        return {key: float(v) for key, v in re.findall(r"(?m)^(\w+)=([-.e+\d]+)$",output)}

    result = {"jar_sha256": sha(a.jar), "source_sha256": sha(a.matrix)}
    check(result["source_sha256"] == SHA, "Restore the pinned GEO matrix before validation")
    params = [a.java,"-jar",a.jar,"cell-embed","--method","tsne","--matrix",a.matrix,
              "--gene-annotations","gene_name,gene_biotype","--metric","spearman",
              "--perplexity","10","--iterations","1000","--seed","1","--no-config"]
    run(*params,"--top-mad","400","--out","ranked")
    folder = tmp/"ranked"
    check("No gene exclusions" in (folder/"WARNINGS.md").read_text(), "Missing scope warning")
    check(json.loads((folder/"analysis-status.json").read_text())["status"]=="completed", "Bad status")
    session = (folder/"session.yaml").read_text()
    for key in ["initial_kl","final_kl","performed_iterations","max_conditional_entropy_error"]:
        result[key] = float(re.search(r"(?m)^"+key+r": (\S+)",session)[1])
    check(0 <= result["final_kl"] < result["initial_kl"], "KL did not decrease")
    check(result["max_conditional_entropy_error"] <= 1e-7, "Failed entropy calibration")
    result.update(compare("panel"))
    run(a.java,"-cp",a.jar,HERE/"ExportAffinities.java","panel.bin","affinities.bin")
    result.update(compare("affinities"))
    check(abs(result["kl_java_p"]-result["final_kl"]) < 1e-10, "Final KL disagrees with R")
    check(abs(result["kl_reference_p"]-result["final_kl"]) < 1e-6, "Independent KL mismatch")
    features = (folder/"features.tsv").read_text().splitlines()[1:]
    (tmp/"genes.tsv").write_text("gene_id\n"+"".join(row.split("\t")[1]+"\n" for row in features))
    run(*params,"--gene-list","genes.tsv","--out","panel")
    result["tables"] = {}
    for name in ["features.tsv","diagnostics.tsv","results.tsv"]:
        result["tables"][name] = sha(folder/name)
        check(sha(tmp/"panel"/name) == result["tables"][name], "Panel replay mismatch in "+name)
    check(sha(a.jar)==result["jar_sha256"] and sha(a.matrix)==SHA,"Inputs changed")
    result.update(status="PASS", samples=506, genes=58395, selected=400, entries_per_metric=506**2,
                  scope="Public control without ComBat or gene exclusions. No study coordinates inferred.")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for key in ["jar","matrix","out"]:
        parser.add_argument("--"+key, type=lambda x: Path(x).resolve(), required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a fresh --out JSON path")
    with tempfile.TemporaryDirectory(prefix="rank-tsne-") as folder:
        result = verify(args,Path(folder))
    with args.out.open("x", encoding="utf-8") as out:
        json.dump(result,out,indent=2,sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
