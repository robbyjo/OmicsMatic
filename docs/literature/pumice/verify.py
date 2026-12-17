# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline comparison with hash-pinned public PUMICE code and example outputs."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import random
import subprocess
import zipfile

parser = argparse.ArgumentParser(description=__doc__)
for name in ("java","jar","work","receipt","rscript","source"):
    parser.add_argument("--"+name,type=Path,required=True)
a = parser.parse_args()
source = a.source.resolve()
d = a.work.resolve()
jar = a.jar.resolve()
java = a.java.resolve()
rscript = a.rscript.resolve()
oracle = Path(__file__).resolve().with_name("reference.R")
pins = {
    "PUMICE.compute_weights.R":"6f53db0bae383c46b024c5fd76fbef17c20e90cc7bbe847b52d1287b1e80a236",
    "PUMICE.nested_cv.R":"b1422be39702166c3af277a3629c7dcc6d2c7640d30ab5b42f747605580ccb6a",
    "nestedcv.zip":"6f18d86f57dd648dc99a47745a99617d84cabb48ec2add003a304a60a3714195",
    "weights.zip":"15430763e83191c05bbb8eff706349125ea8464c195a132dd5b1cf1c7f1dada1",
}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def run(out, *args, code=0):
    cmd = [java,"-jar",jar,"pumice",*args,"--out",out,"--no-config","--no-log"]
    result = subprocess.run(cmd,cwd=d,capture_output=True,timeout=1000)
    text = (result.stderr+result.stdout).decode(errors="replace")
    check(result.returncode==code, text)
    status = json.loads((d/out/"analysis-status.json").read_text())
    check(status["exit_code"]==code, status)
    if code:
        check(("SKIP3" if code==3 else "FAIL2") in text and not list((d/out).glob("*.tsv")), text)


def table(name):
    with (d/name).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def compare(actual, expected, fields):
    x, y = table(actual), table(expected)
    check(len(x)==len(y)>0, actual)
    errors = []
    for r,s in zip(x,y):
        for field in fields.split():
            u,v = float(r[field]),float(s[field])
            check(math.isclose(u,v,rel_tol=1e-10,abs_tol=1e-10),(field,u,v))
            errors.append(abs(u-v))
    return max(errors)


def by_gene(rows):
    result = {r["gene_id"]:(r["type"],r["region"],r["penalty"]) for r in rows}
    check(len(rows)==len(result)==622,"Expected one result per example gene")
    return result


check(not a.receipt.exists(),"Use a new receipt")
for name,pin in pins.items():
    check(sha(source/name)==pin,"Restore pinned input "+name)
d.mkdir(parents=True)
with zipfile.ZipFile(source/"nestedcv.zip") as cv, zipfile.ZipFile(source/"weights.zip") as weights:
    names = sorted(n for n in cv.namelist() if n.startswith("output_nestedcv/result_cv_") and n.endswith(".txt"))
    historical = by_gene(list(csv.DictReader(io.StringIO(weights.read("output_weights/total_cv.txt").decode()),delimiter="\t")))
    rows = []
    for name in names:
        rows.extend(csv.DictReader(io.StringIO(cv.read(name).decode()),delimiter="\t"))
check(len(names)==60 and len(rows)==29372,"Unexpected example")
with (d/"combined.tsv").open("w",newline="",encoding="utf8") as f:
    writer = csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

rng=random.Random(502)
samples=['s%d'%i for i in range(60)]
dosages=[[rng.randint(0,2) for _ in samples] for j in range(6)]
values=[round(4 + 1.7*x - 0.52*y + 0.45*z + rng.gauss(0,0.3),6) for x,y,z in zip(dosages[0],dosages[1],dosages[5])]
dosages[2][1]='NA'
def write(name,rows):
 (d/name).write_bytes(''.join('\t'.join(map(str,r))+'\n' for r in rows).encode())
write('X.tsv',[['snp','overlap',*samples]]+[['v%d'%(i+1),int(i in (0,3)),*x] for i,x in enumerate(dosages)])
write('Y.tsv',[['gene_id',*samples],['GENE1',*values]])
write('sets.tsv',[['type','region','snp_list'],['loop','regionA','v1;v2;v3'],['1000','regionB','v1;v2;v3;v4;v5;v6']])
subprocess.run([rscript,"--vanilla",oracle,source],cwd=d,check=True,timeout=900)
run("selected","select","--cv","combined.tsv")
observed = by_gene(table("selected/selected.tsv"))
check(observed==by_gene(table("ref-selected.tsv")),"Different PUMICE first-minimum choices")
diffs = sorted(k for k,v in observed.items() if v!=historical[k])
check(diffs==["ENSG00000079974","ENSG00000099995","ENSG00000100033","ENSG00000100036"],
      "Unexpected differences from historical weight archive")
training = ["fit","--dosages","X.tsv","--sets","sets.tsv","--expression","Y.tsv","--rscript",rscript]
run("fit",*training,"--source",source)
run("predict","predict","--dosages","X.tsv","--weights","fit/weights.tsv")
check(table("predict/predictions.tsv")==table("fit/predictions.tsv"),"Roundtrip failed")
check([r["sample"] for r in table("predict/predictions.tsv")]==samples,"Sample order")
check(not (d/"fit/warnings.txt").exists(),"Unexpected R warnings or fallback")
run("skip",*training,"--source","absent",code=3)
write("bad.tsv",[["snp","overlap","s0"],["v1",1,3]])
run("fail","predict","--dosages","bad.tsv","--weights","fit/weights.tsv",code=2)
errors = {
    "validation":compare("fit/cv.tsv","ref-cv.tsv","penalty cvm_v R2_avg_v R2_avg_t enc_avg"),
    "lambda":compare("fit/lambda.tsv","ref-lambda.tsv","lambda mse"),
    "coefficient":compare("fit/weights.tsv","ref-beta.tsv","weight"),
    "prediction":compare("predict/predictions.tsv","ref-predictions.tsv","prediction"),
}
receipt = {
    "jar_sha256":sha(jar), "source_sha256":pins, "reference_sha256":sha(oracle),
    "verifier_sha256":sha(Path(__file__)), "validation_rows":len(rows),
    "original_selection_matches":len(observed), "historical_matches":len(observed)-len(diffs),
    "historical_disagreements":diffs, "synthetic_models":len(table("fit/cv.tsv")),
    "synthetic_samples":len(samples), "max_absolute_errors":errors,
    "skip":3,"fail":2, "selected":table("fit/selected.tsv"),
}
with a.receipt.open("x",encoding="utf8",newline="\n") as f:
    json.dump(receipt,f,sort_keys=True,indent=2,allow_nan=False)
    f.write("\n")
print(json.dumps(receipt,sort_keys=True))
