"""Run REMETA v0.9.0 merge on deterministic summary-only controls in private temporary space."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import urllib.request

ASSET = "https://github.com/rgcgithub/remeta/releases/download/v0.9.0/remeta_v0.9.0_x86_64_ubuntu22"
SHA256 = "6cb2b0155fecee89a007890d66e3eb33e251b0600e879f961fc9cc97c24d88b7"
HEADER = ("Name Chr Pos Ref Alt Trait Cohort Model Effect LCI_Effect UCI_Effect Pval AAF Num_Cases "
          "Cases_Ref Cases_Het Cases_Alt Num_Controls Controls_Ref Controls_Het Controls_Alt Info").split()
MODELS = ["REMETA-ACATV-META", "REMETA-BURDEN-META", "REMETA-SKATO-ACAT-META"]
DEF = "NonSyn pLoF,missense,pLoF_missense\npLoF pLoF\n"


def inputs(folder):
    """Distinct groups, overlapping masks, tails, absent tests, prior GENE_P, and SBAT."""
    def entry(gene, pos, model, mask, p, info="SOURCE=CTRL"):
        name = gene + ".GENE" + (("." + mask) if mask != "set" else "")
        return [name, "1", str(pos), "ref", mask, "TEST", "S", model] + ["NA"]*3 + [str(p)] + ["NA"]*9 + [info]

    controls = [
        [(.1,.01,.7), (.3,.05,.4), (.9,.3,.05)],
        [(.0002,1e-28,.012), (.25,1e-10,1), (.36,.88,.95)],
        [(1e-46,1e-75,1e-120), (.99,.7,.998), (.1,.2,.3)],
        [(1,), (), ()], [(1,1), (1,), ()], [(.05,.15), (), (.8,)],
        [(.75,), (.9,.8), (.15,.002)], [(1e-15,1e-16), (1e-14,1e-17), (.52,)],
        [(.5,.5), (.5,), (.5,)], [(1e-280,1e-212), (1e-85,), (.1,.3)],
        [(.25,), (.25,), (.25,)], [(.34,.89), (.98,.99), (.86,.94)],
    ]
    files = [folder / "part1.htp.gz", folder / "part2.htp.gz"]
    rows = [[], []]
    for i,tests in enumerate(controls, 1):
        gene = "CONTROL" + str(i)
        for family, ps in enumerate(tests):
            for j,p in enumerate(ps):
                mask = ["pLoF.0.01", "missense.0.001", "pLoF_missense.0.01"][j]
                rows[j%2].append(entry(gene,i,MODELS[family],mask,p))
        rows[0].append(entry(gene,i,MODELS[0],"unused.0.01",.0000001))
        rows[0].append(entry(gene,i,"GENE_P_NonSyn","set",.0000001))
    for direction, p in [("NEG",.008), ("POS",.22)]:
        rows[0].append(entry("DIRECTION",13,"ADD-WGR-BURDEN-SBAT_"+direction+"_NonSyn-META","set",p))
    rows[0].append(entry("DIRECTION",13,MODELS[0],"pLoF.0.01",.4))
    rows[0].append(entry("TAIL",14,MODELS[0],"pLoF.0.01",0,"LOG10P=400;SOURCE=CTRL"))
    rows[1].append(entry("TAIL",14,MODELS[2],"pLoF.0.01",.008))
    for file, data in zip(files,rows):
        with gzip.open(file,"wt",newline="") as f:
            csv.writer(f,delimiter="\t",lineterminator="\n").writerows([HEADER]+data)
    (folder/"groups.txt").write_text(DEF)
    return ["merge", "--htp", *map(str,files), "--genep-def", str(folder/"groups.txt"), "--include-sbat"]


def run(executable, folder):
    with executable.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest() != SHA256:
            raise ValueError("Check the v0.9.0 Ubuntu 22 executable digest")
    args = inputs(folder)
    result = subprocess.run([executable,*args,"--out",str(folder/"control")],cwd=folder,timeout=45,
                            stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    if result.returncode:
        raise RuntimeError(result.stdout[-600:])
    with gzip.open(folder/"control.merge.remeta.gz","rt") as f:
        data = list(csv.DictReader(f,delimiter="\t"))
    expected = []
    for r in data:
        if r["Alt"] != "set" or "SBAT_" in r["Model"] and "SBAT-META" not in r["Model"]:
            continue
        model = r["Model"]
        for prefix, name in zip(MODELS+["BURDEN-SBAT-META","GENE_P"],["ACATV","BURDEN","SKATO","SBAT","GENE_P"]):
            if model.startswith(prefix+"_"):
                info = dict(v.split("=",1) for v in r["Info"].split(";") if "=" in v)
                expected.append([r["Name"],model[len(prefix)+1:],name,r["Pval"],info["LOG10P"]])
                break
    return {"executable_sha256":SHA256,"rows":sorted(expected),"merged_rows":len(data)}



PAPER_SHA256 = "671ce3888cf4d620c53918b6cb23be51c0cf508cac5e8725b302bc34f7b41376"


def paper_reference(executable, folder, table):
    """Feed each reported component as a singleton mask. No genotypes or fitted scores are inferred."""
    if hashlib.sha256(table.read_bytes()).hexdigest() != PAPER_SHA256:
        raise ValueError("Use the original P127 Supplementary Table 1")
    with table.open() as f:
        components = {}
        for row in csv.DictReader(f):
            if row["Model"] == "GENE_P":
                continue
            for column in ("remeta", "standard"):
                key = (row["Name"], row["Trait"], column)
                components.setdefault(key,{})[row["Model"]] = row["Pval."+column]
    assert len(components) == 294
    with gzip.open(folder/"study.gz","wt",newline="") as f:
        writer = csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(HEADER)
        for i,values in enumerate(components.values(),1):
            for label,model in zip(("ACATV-ACAT","BURDEN-ACAT","SKATO-ACAT"),MODELS):
                writer.writerow([f"ROW{i}.GENE.m.1","1",str(i),"ref","m.1","STUDY","S",model]
                                + ["NA"]*3 + [values[label]] + ["NA"]*9 + ["SOURCE=TABLE"])
    (folder/"study.def").write_text("All m\n")
    subprocess.run([executable,"merge","--htp","study.gz","--genep-def","study.def","--out","study"],
                   cwd=folder,timeout=45,check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    with gzip.open(folder/"study.merge.remeta.gz","rt") as f:
        result = {}
        for r in csv.DictReader(f,delimiter="\t"):
            if r["Model"] == "GENE_P_All":
                info = dict(v.split("=",1) for v in r["Info"].split(";") if "=" in v)
                result[int(r["Name"].split(".")[0][3:])] = info["LOG10P"]
    return [result[i] for i in range(1,295)]

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--remeta",type=Path,required=True)
    parser.add_argument("--report",type=Path,required=True)
    parser.add_argument("--table",type=Path,required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as d:
        result = run(args.remeta.resolve(),Path(d))
        result["table_log10p"] = paper_reference(args.remeta.resolve(),Path(d),args.table.resolve())
    with args.report.open("x") as f:
        json.dump(result,f,indent=2)


if __name__ == "__main__":
    main()
