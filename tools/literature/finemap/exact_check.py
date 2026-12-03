"""Independent six-variant posterior from all 62 configurations allowed by FINEMAP 1.3.1 defaults."""
from itertools import combinations
import json
import math
from pathlib import Path
import re
import subprocess
import sys

def run(jar):
    directory = Path("exact-six")
    directory.mkdir()
    ids = ["v"+str(i+1) for i in range(6)]
    standard_errors = [.04,.035,.05,.038,.042,.047]
    z_scores = [3.2,2.4,1.6,-1.1,.2,-.4]
    axes = [f"{v} 1 {i+1} A G" for i,v in enumerate(ids)]
    z = directory/"data.z"
    z.write_text("rsid chromosome position allele1 allele2 maf beta se\n" +
                 "".join(f"{a} 0.3 {score*se} {se}\n" for a,score,se in zip(axes,z_scores,standard_errors)))
    axis = directory/"axis"
    axis.write_text("rsid chromosome position allele1 allele2\n" + "\n".join(axes) + "\n")
    ld = directory/"data.ld"
    ld.write_text("".join(" ".join("1" if i==j else "0.1" for j in range(6))+"\n" for i in range(6)))
    exe = Path("private-1.3.1/finemap_v1.3.1_x86_64").resolve()
    out = directory/"sss"
    subprocess.run(["java","-jar",str(jar),"finemap","--profile","qtl","--executable",str(exe),"--z",str(z),
                    "--ld",str(ld),"--ld-variants",str(axis),"--samples","574","--out",str(out)],check=True)
    return evaluate(directory,exe,ids)

def evaluate(directory,exe,ids):
    out = directory/"sss"
    (directory/"master").write_text("z;ld;snp;config;cred;n_samples\ndata.z;data.ld;exact.snp;exact.config;exact.cred;574\n")
    pr = {}
    for size in range(1,6):
        for model in combinations(ids,size):
            text = subprocess.check_output([str(exe),"--config","--rsids",",".join(model),"--in-files","master"],cwd=directory,text=True)
            match = re.search(r"Log10-BF of causal configuration\s*:\s*(\S+)",text)
            bayes_factor = 10**float(match[1])
            pr[model] = bayes_factor * (1/(len(ids)-1))**size
    total = math.fsum(pr.values())
    exact = {v:math.fsum(p for m,p in pr.items() if v in m)/total for v in ids}
    def rows(file):
        lines = [s.split() for s in (out/"results/default"/file).read_text().splitlines()]
        return [dict(zip(lines[0],x,strict=True)) for x in lines[1:]]
    got = {r["rsid"]:float(r["prob"]) for r in rows("locus.snp")}
    configs = {tuple(sorted(r["config"].split(","))) for r in rows("locus.config")}
    assert configs and configs<=set(pr) and got.keys()==exact.keys()
    error = max(abs(exact[v]-got[v]) for v in ids)
    missing_mass=math.fsum(p for m,p in pr.items() if m not in configs)/total
    # The standalone --config report rounds log10 BF to three significant digits.
    assert error<0.002 and missing_mass<0.002,(error,missing_mass)
    return dict(variants=len(ids),all_nonempty_models=len(pr),searched_models=len(configs),
                omitted_model_mass=missing_mass,max_pip_difference_from_enumeration=error)

if __name__=="__main__":
    if sys.argv[2:]==["--evaluate-existing"]:
        result=evaluate(Path("exact-six"),Path("private-1.3.1/finemap_v1.3.1_x86_64").resolve(),["v"+str(i+1) for i in range(6)])
    else:
        result=run(Path(sys.argv[1]).resolve())
    Path("exact-result.json").write_text(json.dumps(result,indent=2)+"\n")
