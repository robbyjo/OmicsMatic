#!/usr/bin/env python3
"""Run original LTPI separately and verify its numerical bytes against the packaged operations."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

DIRECT = """import sys,runpy,random,numpy as np
from pathlib import Path
src,seed,*flags=sys.argv[1:]; random.seed(int(seed)); np.random.seed(int(seed))
sys.path.insert(0,src); entry=str(Path(src)/'LTPI.py');sys.argv=[entry,*flags];runpy.run_path(entry,run_name='__main__')
"""


def verify(ok, message):
    if not ok:
        raise RuntimeError(message)


def rows(p):
    with p.open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","source","python","out"):
        p.add_argument("--"+key, required=True, type=Path)
    p.add_argument("--source-commit", required=True)
    a = p.parse_args()
    jar, src, py, out = (v.absolute() for v in (a.jar,a.source,a.python,a.out))
    out.mkdir(parents=True, exist_ok=False)
    ex = src/"example"
    binary = ["--bin",ex/"binput.txt","--prevalence",ex/"prevalence.txt","--gencov",ex/"genetic_covariance_bin.txt"]
    quant = ["--con",ex/"qinput.txt","--gencov",ex/"genetic_covariance_con.txt"]
    select = ["--pi","trait_C","--gencov",ex/"genetic_covariance_bin.txt"]
    java = ["java","-jar",jar,"ltpi"]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
    cases, controls = {}, {}

    def run(cmd, name, expected=0):
        with (out/(name+".txt")).open("wb") as log:
            rc = subprocess.run(list(map(str,cmd)), env=env, stdout=log, stderr=subprocess.STDOUT, timeout=400).returncode
        verify(rc==expected, f"{name} returned {rc}, expected {expected}")

    def compare(name, mode, flags, seed=143, bout=None):
        direct, pack = out/(name+"-direct"),out/(name+"-adapter")
        cmd = [py,"-I","-B","-c",DIRECT,src,seed,*flags]
        cli = [*java,mode+"-original",*flags,"--python",py,"--source-dir",src,"--seed",seed,"--out",pack]
        if mode=="select":
            cmd.append("--pick")
        if bout:
            cmd.extend(["--bout",out/(bout+"-direct")])
            cli.extend(["--bout",out/(bout+"-adapter")/"result"])
        run([*cmd,"--out",direct],name+"-direct")
        run(cli,name+"-adapter")
        files = {}
        for ext in (".ltpi_scores.gz",".config_summary",".selected_traits",".shrinkage_value",".r2_summary"):
            d, j = Path(str(direct)+ext),pack/("result"+ext)
            verify(d.exists()==j.exists(),name+" original output presence "+ext)
            if not d.exists():
                continue
            dec = gzip.decompress if ext.endswith(".gz") else bytes
            data = dec(d.read_bytes())
            verify(data==dec(j.read_bytes()),name+" source output "+ext)
            if ext.endswith(".gz"):
                verify(data==(pack/"ltpi_scores.tsv").read_bytes(),name+" uncompressed TSV")
            files[ext] = dict(sha256=hashlib.sha256(data).hexdigest(),lines=len(data.splitlines()))
        settings = {x["key"]:x["value"] for x in rows(pack/"settings.tsv")}
        rec = dict(operation=mode+"-original",source_outputs_identical=True,files=files,target=settings["target"],seed=seed)
        if mode!="select":
            vals = [float(r["LTPI"]) for r in rows(pack/"ltpi_scores.tsv")]
            verify(bool(vals) and all(map(math.isfinite,vals)),name+" finite estimates")
            rec.update(rows=len(vals),min_score=min(vals),max_score=max(vals))
        if (pack/"selected-traits.tsv").exists():
            rec["selected_traits"] = [r["trait"] for r in rows(pack/"selected-traits.tsv")]
        cases[name] = rec
        return pack

    base = compare("release-binary","binary",binary)
    compare("release-quantitative","quantitative",quant,bout="release-binary")
    compare("release-select","select",select)
    repeat = compare("seed-repeat","binary",binary)
    changed = compare("changed-seed","binary",binary,144)
    original = (base/"ltpi_scores.tsv").read_bytes()
    verify(original==(repeat/"ltpi_scores.tsv").read_bytes() and original!=(changed/"ltpi_scores.tsv").read_bytes(),"seed fidelity")
    compare("rank-binary","binary",[*binary,"--rint","--nsample","2500"])
    compare("rank-quantitative","quantitative",[*quant,"--rint"],bout="rank-binary")
    compare("target-only","select",[*select,"--Q","1"])
    verify(cases["target-only"]["selected_traits"]==["trait_C"] and not cases["target-only"]["files"],"source target-only handling")
    compare("fit-select","binary",[*binary,"--pick","--Q","2","--nsample","3000"])
    ordered = out/"target-B.txt"
    h,x,y,z = (ex/"prevalence.txt").read_text().splitlines()
    ordered.write_text("\n".join([h,y,x,z])+"\n")
    alt = list(binary); alt[3] = ordered
    compare("named-target","binary",[*alt,"--pi","trait_B","--nsample","3500"])
    cov = out/"environment.tsv"
    cov.write_text("trait_A\ttrait_B\ttrait_C\n0.5\t0.01\t0.02\n0.01\t0.5\t0.03\n0.02\t0.03\t0.5\n")
    compare("environment","binary",[*binary,"--envcov",cov,"--nsample","2000"])

    def fail(name,mode,flags,rc,token,source=src,python=py):
        dest = out/(name+"-adapter")
        run([*java,mode+"-original",*flags,"--source-dir",source,"--python",python,"--out",dest],name,rc)
        verify(token.lower() in (dest/"WARNINGS.md").read_text().lower() and
               all(not (dest/f).exists() for f in ["ltpi_scores.tsv","selected-traits.tsv"]),name+" diagnostic")
        controls[name] = dict(exit=rc,warning_contains=token,no_scientific_output=True)
    fail("target-mismatch","binary",[*binary,"--pi","trait_B"],2,"reorder")
    fail("absent-target","select",["--pi","unknown","--gencov",ex/"genetic_covariance_bin.txt"],2,"missing")
    fail("missing-prefix","quantitative",[*quant,"--bout",out/"absent"],2,"Missing")
    fail("missing-python","select",select,3,"runtime_install.py",python=out/"absent-python")
    fail("missing-source","select",select,3,"runtime_install.py",source=out/"no-source")
    corrupt = out/"changed-source"
    corrupt.mkdir(); (corrupt/"LTPI.py").write_text("altered")
    fail("changed-source","select",select,3,"checksum",source=corrupt)
    bad_input = out/"bad-codes.tsv"
    bad_input.write_text("IID\ttrait_A\ttrait_B\ttrait_C\n0\t2\t1\t0\n")
    bad = list(binary); bad[1] = bad_input
    fail("bad-binary-state","binary",bad,2,"other than 0, 1, or X")
    run([py,"-B",src/"LTPI.py",*bad,"--out",out/"invalid-direct"],"invalid-direct",1)
    controls["bad-binary-state"]["direct_exit"] = 1
    fail("upstream-shrink","binary",[*binary,"--shrink","B"],2,"iterated_covariance_optimization")
    run([py,"-B",src/"LTPI.py",*binary,"--shrink","B","--out",out/"shrink-direct"],"shrink-direct",1)
    verify("iterated_covariance_optimization" in (out/"shrink-direct.txt").read_text(),"raw shrink failure")
    controls["upstream-shrink"]["direct_exit"] = 1
    doc = dict(status="PASS",version="1.0",source_commit=a.source_commit,jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),
               upstream_commit="e12c6ffd3fd447c34643485395babdc0db564619",cases=cases,controls=controls,
               same_seed_identical=True,different_seed_changes_ghk=True,comparison="All original scientific output payloads compared byte-for-byte after gzip decompression.")
    (out/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(doc,indent=2)+"\n")
    print("PASS",len(cases),"comparisons and",len(controls),"expected outcomes")


if __name__=="__main__":
    main()
