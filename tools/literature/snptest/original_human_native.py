#!/usr/bin/env python3
"""Compare the native additive and interaction analyses with R glm on observed human genotypes."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("omicsmatic","panel","reference","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--java",default="java")
    a = p.parse_args()
    a.out.mkdir(mode=0o700)
    with a.reference.open() as f:
        r = {(i["rsid"],i["design"]):i for i in csv.DictReader(f,delimiter="\t")}
    provenance = json.loads((a.panel/"panel-provenance.json").read_text())
    info = {"scope":"Observed human genotypes with synthetic outcome and modifier","source_panel":provenance,
            "r_reference_sha256":sha(a.reference),"omicsmatic_jar_sha256":sha(a.omicsmatic),"comparisons":{}}
    for design in ("additive","hierarchical"):
        dest = a.out/design
        cmd = [a.java,"-jar",a.omicsmatic.absolute(),"snptest","newml","--gen",a.panel/"cohort.gen","--sample",a.panel/"cohort.sample",
               "--pheno","synthetic_case","--covariates","sex_cov","--out",dest]
        if design == "hierarchical":
            cmd += ["--interaction","modifier"]
        with (a.out/(design+".log")).open("w") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=1800)
        fields = {"beta_add":"beta","se_add":"se","p_add":"p_joint"} if design=="additive" else {
            "beta_g_ref":"beta","se_g_ref":"se","beta_gxe":"interaction_beta","se_gxe":"interaction_se",
            "p_joint":"p_joint","p_interaction":"p_interaction"}
        err = dict.fromkeys(fields,0.0)
        with (dest/"results.tsv").open() as f:
            rows = list(csv.DictReader(f,delimiter="\t"))
        assert len(rows)==provenance["variants"] and {i["rsid"] for i in rows}=={k[0] for k in r if k[1]==design}
        for row in rows:
            rr = r[row["rsid"],design]
            assert int(row["n"])==provenance["samples"]
            for key,rkey in fields.items():
                v=abs(float(row[key])-float(rr[rkey])); assert math.isfinite(v)
                err[key]=max(err[key],v)
        info["comparisons"][design]={"variants":len(rows),"max_abs_native_vs_r_glm":err}
    info["within_tolerance_1e-4"]=all(x<=1e-4 for d in info["comparisons"].values() for x in d["max_abs_native_vs_r_glm"].values())
    (a.out/"HUMAN-NATIVE.json").write_text(json.dumps(info,indent=2)+"\n")
    if not info["within_tolerance_1e-4"]:
        raise SystemExit("Numeric comparison exceeded 1e-4. Review the saved report.")


if __name__=="__main__":
    main()
