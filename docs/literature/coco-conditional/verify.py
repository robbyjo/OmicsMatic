"""Verify an OmicsMatic JAR against pinned CoCo and coTWAS scripts on synthetic data."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import urllib.request

if not __debug__:
    raise SystemExit("Enable Python assertions before running this check.")

COCO = "theboocock/coco/35bf5e76001312bc4e0ac45d263e6c7bff41e473/R/"
STUDY = ("fabiana1rossi/coTWAS/088fed14499626694aec303f6924164674c54a3a/"
         "STEP13.coTWAS_Analysis/conditional_analysis/")
INPUTS = {
    "prep_dataset_coco.R": "1d157aeaebca0111f9c052e09959371d30b3557fd7ae8445725fc8c93278347f",
    "get_betas.R": "1b4f8ed1d29e46da8cf741a1e30c8a7bcbf7905bd9adfc0dac6950fff6621dd8",
    "stepwise_run.R": "5c9417839aa320a8868c546de8f08226852690f9b366e28cbcaede2e8dfbf6d2",
    "conditional_algebra.R": "5f2ca25f8fb72a747d9ed14d711b44141eef0995c7f452e30bb29ca819fc6baa",
    "5.stepwise.conditional.R": "c10dc2e46077e1c26a8d2d3e8714a793921dbc8199d58b8efc40c357e9dd992e",
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def save(path, records):
    with path.open("x", newline="", encoding="utf8") as f:
        csv.writer(f, delimiter="\t").writerows(records)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(label, code, *options):
    dest = root/label
    result = subprocess.run([args.java,"-jar",args.jar,"coco-conditional","stepwise",*options,
                             "--out",dest,"--no-log","--no-config"], cwd=root, text=True,
                            capture_output=True, timeout=120)
    assert result.returncode==code, (label,result.returncode,result.stderr)
    assert json.loads((dest/"analysis-status.json").read_bytes())["exit_code"]==code
    if code:
        assert ("SKIP3" if code==3 else "FAIL2") in result.stderr
        assert not list(dest.glob("*.tsv"))
    return dest


parser = argparse.ArgumentParser(description=__doc__)
for flag in ("java","jar","rscript","work","receipt","source"):
    parser.add_argument("--"+flag,type=lambda s: Path(s).resolve(),required=flag!="source")
args = parser.parse_args()
root = args.work
assert not args.receipt.exists()
root.mkdir(parents=True)
source = root/"upstream"
source.mkdir()
for name,digest in INPUTS.items():
    path = source/name
    if args.source:
        buf = (args.source/name).read_bytes()
    else:
        url = "https://raw.githubusercontent.com/" + (STUDY if name.startswith("5.") else COCO) + name
        with urllib.request.urlopen(url,timeout=60) as response:
            buf = response.read()
    assert hashlib.sha256(buf).hexdigest()==digest, name
    path.write_bytes(buf)

header = ["Region","ID","GVAR","N","beta","SE","p"]
data = [header,["solo","singleton",.72,301,.083,.026,.0019]]
index = [["Region","file"]]


def matrix(region,ids,entries):
    index.append([region,region+".tsv"])
    save(root/(region+".tsv"),[["ID",*reversed(ids)]]+
         [[name,*reversed(row)] for name,row in zip(ids,entries,strict=True)])


# A positive definite correlation block with varying GVAR, N and both signs.
ids = ["g%02d"%i for i in range(31)]
for i,name in reversed(list(enumerate(ids))):
    b = .13*math.cos(i*.85)+.0011*i
    s = .022+.013*(i%4)
    data.append(["dense",name,.37+.1*(i%6),251+i*11,b,s,math.erfc(abs(b/s)/math.sqrt(2))])
matrix("dense",ids,[[(-.42)**abs(i-j) for j in range(len(ids))] for i in range(len(ids))])

# Matrix order wins when pre-sort betas repeat. The first row in the input
# has a smaller nominal P but the same beta as the earlier matrix row.
for row in [["dup",.5,410,.25,.04,.000001],["a",.52,490,.25,.042,.00001],
            ["b",.8,503,-.11,.048,.023],["empty",.4,270,.18,.052,.001],
            ["absent",.34,302,.035,.031,.25]]:
    data.append(["edge",*row])
matrix("edge",["a","b","dup","empty"],
       [[1,.9,.1,"NA"],[.9,1,.2,"NA"],[.1,.2,1,"NA"],["NA"]*4])
data.extend([["zero","lead",1,300,.22,.04,.0001],["zero","zero",1,300,0,.043,1]])
matrix("zero",["lead","zero"],[[1,0],[0,1]])
save(root/"stats.tsv",data)
save(root/"matrices.tsv",index)
ref = Path(__file__).with_name("reference.R")
subprocess.run([args.rscript,"--vanilla",ref,source],cwd=root,check=True,timeout=90)
result = run("ok",0,"--input",root/"stats.tsv","--matrices",root/"matrices.tsv")
actual,expected = read(result/"results.tsv"),read(root/"expected.tsv")
assert len(actual)==len(expected)==35
fields = ["beta_old","se_old","z_old","p_old","beta_new","se_new","z_new","p_new",
          "Adjusted_Beta","Adjusted_OR","p_new.adjusted"]
errors = dict.fromkeys(fields,0.)
for a,b in zip(actual,expected,strict=True):
    for k in ("Region","step","rsid"):
        assert a[k]==b[k], (a,b)
    for k in fields:
        x,y = float(a[k]),float(b[k])
        assert math.isfinite(x) and math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-13), (k,x,y,a)
        errors[k] = max(errors[k],abs(x-y))
    assert a["fdr_01"]==str(float(b["p_new.adjusted"])<=.01).lower()
assert {r["ID"]:r["reason"] for r in read(result/"omitted.tsv")} == {
    "empty":"absent_or_all_NA","absent":"absent_or_all_NA","dup":"duplicate_beta"}
assert read(result/"unselected.tsv")==[{"Region":"zero","ID":"zero"}]
assert (result/"WARNINGS.md").is_file()
run("skip",3,"--input",root/"stats.tsv")
save(root/"pair.tsv",[header,["bad","x",1,350,.22,.04,.001],["bad","y",1,350,-.06,.05,.2]])
save(root/"bad-index.tsv",[index[0],["bad","collinear.tsv"]])
save(root/"collinear.tsv",[["ID","x","y"],["x",1,-.93],["y",-.93,1]])
run("collinear",2,"--input",root/"pair.tsv","--matrices",root/"bad-index.tsv")
# An indefinite selected block cannot be conditioned on at the fourth step.
save(root/"singular.tsv",[header,*[["bad",str(i),1,1000,b,.04,.01]
                                   for i,b in enumerate([.3,.25,.2,.001])]])
save(root/"block.tsv",[["ID","0","1","2","3"],["0",1,-.6,-.6,0],["1",-.6,1,-.6,0],
                       ["2",-.6,-.6,1,0],["3",0,0,0,1]])
save(root/"block-index.tsv",[index[0],["bad","block.tsv"]])
block = run("singular",2,"--input",root/"singular.tsv","--matrices",root/"block-index.tsv")
assert "Singular conditioning" in (block/"WARNINGS.md").read_text()
record = dict(jar_sha256=sha(args.jar),verifier_sha256=sha(Path(__file__)),reference_sha256=sha(ref),
              sources=INPUTS,versions=(root/"versions.txt").read_text().splitlines(),
              tool="coco-conditional",data="synthetic",regions=4,returned=len(actual),
              max_abs_errors=errors,checked_exits=[0,2,3])
with args.receipt.open("x",encoding="utf8") as f:
    print(json.dumps(record,indent=2),file=f)
print(json.dumps(record))
