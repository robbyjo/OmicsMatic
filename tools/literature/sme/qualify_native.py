"""Qualify SME against the unmodified R 0.0.1 release and explicit dense equations."""
import argparse
import csv
import hashlib
import json
import math
import random
import subprocess
from pathlib import Path

MODES = ("all", "gxg", "ld", "both", "empty")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(cmd, logfile):
    with logfile.open("x") as log:
        subprocess.run([str(s) for s in cmd], stdout=log, stderr=subprocess.STDOUT, check=True)


def prepare(work, exporter):
    work.mkdir(exist_ok=False)
    rng = random.Random(8302)
    n, p = 96, 24
    (work / "panel.fam").write_text("".join(f"{i+1} id{i+1} 0 0 0 -9\n" for i in range(n)))
    (work / "panel.bim").write_text("".join(f"1\tv{j+1}\t0\t{j+1}\tA\tC\n" for j in range(p)))
    bed = bytearray((0x6c, 0x1b, 1))
    rows = []
    for j in range(p):
        freq = .14 + (j % 7) * .055
        row = [(rng.random() < freq) + (rng.random() < freq) for _ in range(n)]
        codes = [(0,2,3)[g] for g in row]
        if j == 4:
            codes[9] = 1
            row[9] = 0
        for i in range(0,n,4):
            bed.append(sum(c << (2*k) for k,c in enumerate(codes[i:i+4])))
        rows.append(row)
    (work/"panel.bed").write_bytes(bed)
    (work/"allele2.txt").write_text("".join(" ".join(map(str,row))+"\n" for row in rows))
    traits = [rng.gauss(0,1) + .5*rows[2][i]*rows[16][i] + .3*rows[7][i] for i in range(n)]
    traits[5:8] = ["NA", "-9", "0"]
    (work/"trait.txt").write_text("FID IID trait\n"+"".join(f"{i+1} id{i+1} {v}\n" for i,v in enumerate(traits)))
    (work/"focal.txt").write_text("v3\nv8\nv14\n")
    with (work/"trace.tsv").open("x") as probes:
        subprocess.run([str(exporter),str(work/"panel.fam"),"123","16"],stdout=probes,check=True)
    oracle = Path(__file__).with_name("native_reference.R")
    for mode in MODES:
        run(["Rscript","--vanilla",oracle,work,mode],work/(mode+"-oracle.log"))


def read(path):
    with path.open() as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    keys={(r["id"],r["component"]):r for r in rows}
    if len(rows)!=len(keys):
        raise ValueError("Duplicate component rows in "+str(path))
    return keys


def compare(first, second):
    x,y=read(first),read(second)
    if len(x)!=9 or x.keys()!=y.keys(): raise ValueError("Different locus/component sets")
    result={}
    for field in ("vc","se","pve","p"):
        maximum=0.0
        undefined=0
        for key in x:
            a,b=x[key][field],y[key][field]
            if a in ("NA","NaN") or b in ("NA","NaN"):
                if a not in ("NA","NaN") or b not in ("NA","NaN"): raise ValueError((key,field,a,b))
                undefined+=1
                continue
            u,v=float(a),float(b)
            if not math.isclose(u,v,rel_tol=1e-9,abs_tol=1e-9): raise ValueError((key,field,a,b))
            maximum=max(maximum,abs(u-v))
        result[field]=dict(max_abs_error=maximum,finite=9-undefined,undefined=undefined)
    return result


def check(work, jar, out):
    out.mkdir(exist_ok=False)
    report=dict(jar_sha256=sha(jar),samples=96,phenotypes_observed=94,variants=24,
                selected_variants=3,seed=123,trace_vectors=16,input_sha256={},cases={})
    report.update(scope="Deterministic synthetic numerical controls; exact traces checked independently in R",
                  original_version="0.0.1", original_archive_sha256="b0efbd0e7091e304e73eea1787732281dc57d3bb4ea447fb840fb93ce87386e8",
                  reference_R_sha256=sha(Path(__file__).with_name("native_reference.R")),
                  trace_exporter_sha256=sha(Path(__file__).with_name("trace_vectors.cpp")))
    for name in ("panel.bed","panel.bim","panel.fam","allele2.txt","trait.txt","trace.tsv","focal.txt"):
        report["input_sha256"][name]=sha(work/name)
    for mode in MODES:
        for method in ("probes","exact"):
            tag=mode+"-"+method
            dest=out/tag
            cmd=["java","-jar",jar,"sme","fit","--bfile",work/"panel","--phenotypes",work/"trait.txt",
                 "--sample-key","fid-iid","--variants",work/"focal.txt","--out",dest]
            if method=="probes": cmd+=["--trace-vectors",work/"trace.tsv"]
            if mode!="all": cmd+=["--mask",work/(mode+".h5")]
            run(cmd,out/(tag+".log"))
            with (dest/"diagnostics.tsv").open() as stream:
                diagnostics=list(csv.DictReader(stream,delimiter="\t"))
            assert (dest/"WARNINGS.md").exists() and len(diagnostics)==3
            case=dict(results_sha256=sha(dest/"results.tsv"),components_sha256=sha(dest/"components.tsv"),
                      diagnostic_status=[r["status"] for r in diagnostics],
                      mask_divisors=[int(r["interaction_divisor"]) for r in diagnostics],
                      active_partners=[int(r["active_partners"]) for r in diagnostics])
            if mode=="empty":
                assert all(r["status"]=="NO_ACTIVE_PARTNERS" for r in diagnostics)
                assert all(r["p"]=="NA" for r in read(dest/"components.tsv").values())
            else:
                case["dense_R"]=compare(dest/"components.tsv",work/(mode+"-"+method+"-tsv"))
                if method=="probes": case["direct_SME_0_0_1"]=compare(dest/"components.tsv",work/(mode+"-original.tsv"))
            report["cases"][tag]=case
    report["status"]="PASS"
    (out/"NATIVE-QUALIFICATION.json").write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_subparsers(dest="step",required=True)
    prep=mode.add_parser("prepare")
    prep.add_argument("--exporter",type=Path,required=True)
    qual=mode.add_parser("check")
    qual.add_argument("--jar",type=Path,required=True)
    qual.add_argument("--out",type=Path,required=True)
    for part in (prep,qual): part.add_argument("--work",type=Path,required=True)
    a=parser.parse_args()
    if a.step=="prepare": prepare(a.work.resolve(),a.exporter.resolve())
    else: check(a.work.resolve(),a.jar.resolve(),a.out.resolve())
