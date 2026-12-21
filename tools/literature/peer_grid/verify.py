#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Reproduce six source checks and compare PEER grid scans with independent R models."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tempfile
import zipfile

import benchmark
import figures
import studies
from studies import require, source

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LIT = ROOT/"docs/literature"


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def hashes(folder):
    return {p.relative_to(folder).as_posix(): sha(p) for p in sorted(folder.rglob("*")) if p.is_file()}


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def read(path):
    return json.loads(path.read_bytes())


def prepare(args):
    d = args.examples
    d.mkdir()
    args.refs.mkdir(exist_ok=True, parents=True)
    sources, paper = studies.check(args.refs,d)
    extra, fig = figures.prepare(args.refs,d)
    sources.update(extra)
    inputs = read(LIT/"predictdb/REFERENCE-GCS.json")
    lead = read(LIT/"apex/STUDY-REFERENCES.json")
    for name in benchmark.PINS:
        if name == "P212-leads.txt":
            meta = lead["members"]["sources/SuppTable2_SkeleMuscleLeadVariants_hg38.txt"]
        else:
            meta = inputs[name]
        source(args.refs,sources,name,meta["source"],meta["sha256"])
    lock = read(HERE.parent/"plink-runtime-lock.json")["archives"]["plink2"]
    require(sha(args.plink) == lock["members"]["plink2.exe"], "Supply the pinned PLINK 2 from plink-runtime-lock.json")
    cohort = benchmark.prepare(args.refs,d/"measured",args.plink)
    sample(d/"grid",185,100)
    sample(d/"native",96,2,True)
    sample(d/"original",8,2)
    original(d/"original",LIT/"peer-workflow-checkpoint")
    table(d/"p203.tsv",[["factors","gene_id","variant_id","p"]]+[
        [k,"g"+str(i),"v"+str(i),0.04 if i < n else 0.05]
        for k,n in zip(range(5,51,5),[1,2,3,5,5,4,3,2,1,0]) for i in range(5)])
    return sources, paper, fig, cohort


def table(path, rows):
    path.write_bytes("".join("\t".join(map(str,row))+"\n" for row in rows).encode())


def sample(folder, n, maximum, fit=False):
    folder.mkdir()
    rng = random.Random(758)
    samples = ["S"+str(i+1) for i in range(n)]
    factors = [[rng.gauss(0,1) for _ in samples] for _ in range(maximum)]
    genotype = [[rng.randrange(3) for _ in samples] for _ in range(10)]
    expression = [[rng.gauss(0,1) + (1 if j<4 else 0.1)*genotype[j][i] +
                   (3.7*factors[[8,18,28,0,88][j]][i] if maximum==100 and j!=3 else 1.1*factors[j%2][i]) for i in range(n)] for j in range(5)]
    table(folder/"expression.tsv", [["feature_id",*samples]]+[[f"g{j}",*v] for j,v in enumerate(expression)])
    table(folder/"genotypes.tsv", [["variant_id",*samples]]+[[f"v{j}",*v] for j,v in enumerate(genotype)])
    table(folder/"pairs.tsv", [["gene_id","variant_id"]]+[[f"g{j}",f"v{k}"] for j in range(5) for k in range(10)])
    if fit:
        matrix = []
        for j in range(65):
            loadings = [rng.gauss(0,1),rng.gauss(0,1)]
            matrix.append([f"t{j}"]+[sum(w*x[i] for w,x in zip(loadings,factors))
                                        + rng.gauss(0,0.4) for i in range(n)])
        table(folder/"peer.tsv", [["feature_id",*samples]]+matrix)
    else:
        table(folder/"factors.tsv", [["sample_id"]+[f"PEER{j+1}" for j in range(maximum)]]
              + [[sid,*v] for sid,v in zip(samples,zip(*factors))])


def original(folder, checkpoint):
    source = "current/adapter-preflight-1/DENSE-capture/"
    target = folder/"capture"
    index = json.loads((checkpoint/"INVENTORY.json").read_bytes())
    with zipfile.ZipFile(checkpoint/"checks.zip") as z:
        for key, meta in index.items():
            if not key.startswith(source):
                continue
            dest = target/key[len(source):]
            require(dest.resolve().is_relative_to(target.resolve()), "Check PEER inventory")
            dest.parent.mkdir(exist_ok=True, parents=True)
            data = z.read("blobs/"+meta["sha256"])
            require(hashlib.sha256(data).hexdigest() == meta["sha256"], "PEER checkpoint digest")
            dest.write_bytes(data)


def verify(args, scratch):
    d = args.examples
    sources, paper, fig, cohort = prepare(args)
    inputs = hashes(d)
    products, statistics, selected = {}, {}, {}

    def run(name, opts, code=0):
        target = scratch/name
        proc = subprocess.run([args.java,"-jar",args.jar,"peer-tools","select",*opts,"--out",target],
                              capture_output=True)
        require(proc.returncode == code, (name,proc.stderr[-600:]))
        require(read(target/"analysis-status.json")["exit_code"] == code, name)
        if code:
            require(b"FAIL2" in proc.stderr and not list(target.glob("*.tsv")), "Partial failed result")
            return
        products[name] = {p.name:sha(p) for p in target.glob("*.tsv")}
        selected[name] = rows(target/"selection.tsv")
        return target

    for profile in ("p019","p104","p219"):
        grid = {"p019":fig["p019_grid"],"p104":None,
                "p219":",".join(str(k) for k,n in paper["P219"]["approximate_points"])}[profile]
        options = ["--profile",profile,"--counts",d/(profile+".tsv")]
        if grid:
            options.extend(["--grid",grid])
        run(profile,options)
        if profile != "p219":
            actual = {r["group"]:int(r["selected"]) for r in selected[profile]}
            require(actual == fig[profile], ("Check published figure",actual))
        else:
            require(selected[profile][0]["status"] == "REVIEW_OVERFITTING" and
                    selected[profile][0]["selected"] == "NA", "P219 requires review")
    run("endo",["--profile","p104","--counts",d/"endo.tsv"],2)
    run("p203",["--profile","p203","--tests",d/"p203.tsv"])
    require(selected["p203"][0]["selected"] == "20", "Synthetic tie")
    for n,count in [(149,15),(150,30),(249,30),(250,45),(349,45),(350,60)]:
        name = "p183-"+str(n)
        run(name,["--profile","p183","--samples",str(n)])
        require(int(selected[name][0]["selected"]) == count, "Sample band")

    for name in ("original","native","grid","measured"):
        folder = d/name
        flags = ["--expression",folder/"expression.tsv","--genotypes",folder/"genotypes.tsv",
                 "--pairs",folder/"pairs.tsv"]
        correction, alpha = ("none","1e-5") if name in ("measured","grid") else ("bh","0.05")
        if name == "grid":
            flags.extend(["--profile","p212"])
        else:
            settings = "0,5,10,15,20" if name == "measured" else "0,1,2"
            flags.extend(["--profile","max","--grid",settings,"--alpha",alpha,
                          "--adjust",correction,"--unit","genes"])
        if name == "measured":
            flags.extend(["--covariates",folder/"covariates.tsv"])
        if name == "original":
            flags.extend(["--capture",folder/"capture"])
        elif name == "native":
            flags.extend(["--peer-matrix",folder/"peer.tsv"])
        else:
            flags.extend(["--factors",folder/"factors.tsv"])
        target = run(name,flags)
        stats = json.loads(subprocess.check_output([args.rscript,"--vanilla",HERE/"compare.R",folder,
                                                   target,correction,alpha,"genes"]))
        statistics[name] = stats
        if name == "measured":
            require(stats["discoveries"] == [6,8,8,8,8] and stats["tests"] == 3985, stats)
            require(selected[name][0]["selected"] == "5", "Check maximum rule")
            cov = rows(folder/"covariates.tsv")
            latent = rows(folder/"factors.tsv")
            chosen = rows(target/"selected-covariates.tsv")
            require(len(chosen) == 445 and all(
                row["sample_id"] == base["sample_id"] == factor["sample_id"] and
                len(row) == 12 and all(float(row[k]) == float(x) for k,x in base.items() if k!="sample_id") and
                all(float(row["PEER"+str(k)]) == float(factor["PEER"+str(k)]) for k in range(1,6))
                for row,base,factor in zip(chosen,cov,latent)), "Selected design differs")
        if name == "grid":
            counts = stats["discoveries"]
            first = next((10*i for i in range(10) if counts[i] and
                          (counts[i+1]-counts[i])/counts[i] < 0.01), None)
            require(first is not None and int(selected[name][0]["selected"]) == first, "Check P212")
    require(inputs == hashes(d), "Control inputs changed")
    return dict(jar_sha256=sha(args.jar),sources=sources,article=paper,figures=fig,cohort=cohort,
                plink_sha256=sha(args.plink),inputs=inputs,products=products,statistics=statistics,
                selected=selected,endo_invalid_grid_exit=2)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","refs","examples","out","plink"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--java",default="java")
    p.add_argument("--rscript",default="Rscript")
    args = p.parse_args()
    require(not args.examples.exists() and not args.out.exists(), "Choose new example and report paths")
    with tempfile.TemporaryDirectory(prefix="peer-check-") as scratch:
        report = verify(args,Path(scratch))
    with args.out.open("x",encoding="utf8") as stream:
        json.dump(report,stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
