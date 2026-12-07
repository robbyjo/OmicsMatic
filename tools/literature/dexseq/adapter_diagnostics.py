"""Exercise packaged upstream DEXSeq skips, malformed inputs, failed fits and output protection."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--jar",type=Path,required=True)
p.add_argument("--library",type=Path,required=True)
p.add_argument("--work",type=Path,required=True)
p.add_argument("--receipt",type=Path,required=True)
o=p.parse_args()
o.work.mkdir(parents=True,exist_ok=True)
def data(name,text):
    path=o.work/name
    path.write_text(text)
    return str(path.resolve())
samples=data("samples.tsv","sample_id\tcondition\tbatch\ns01\tA\tX\ns02\tA\tX\ns03\tB\tY\ns04\tB\tY\n")
header="gene_id\tfeature_id\ts01\ts02\ts03\ts04\n"
counts=data("counts.tsv",header+"G\tE1\t10\t20\t10\t40\nG\tE2\t13\t21\t9\t50\n")
fractions=data("frac-count.tsv",header+"G\tE1\t0.5\t2\t3\t4\n")
zeros=data("zeros.tsv",header+"G\tE1\t0\t0\t0\t0\nG\tE2\t0\t0\t0\t0\n")
dup=data("duplicate.tsv",header+"G\tE1\t1\t2\t3\t4\nG\tE1\t2\t3\t4\t5\n")
san=data("sanitize.tsv",header+"G\tE:1\t1\t2\t3\t4\nG\tE1\t2\t3\t4\t5\n")
cases=[
 ("missing-counts",3,{"counts":str(o.work/"missing-counts.tsv")},"Restore the named input"),
 ("missing-r",3,{"rscript":str(o.work/"unavailable-Rscript")},"Cannot launch --rscript"),
 ("absent-release",3,{"release":"0.0.0"},"Requested DEXSeq 0.0.0"),
 ("wrong-axes",2,{"samples":data("wrong.tsv","sample_id\tcondition\ns01\tA\ns02\tB\n")},"exactly the sample"),
 ("fractional-standard",2,{"counts":fractions},"nonnegative integers"),
 ("duplicate-feature",2,{"counts":dup},"duplicate gene_id"),
 ("identifier-collision",2,{"counts":san},"sanitization"),
 ("confounded-condition",2,{"covariates":"batch"},"fully confounded"),
 ("all-zero-counts",2,{"counts":zeros},"exited 2"),
 ("incompatible-usage",2,{"fractions":counts,"abundance":counts},"Select one"),
 ("unknown-profile",2,{"profile":"P999"},"standard or p201")]
base={"counts":counts,"samples":samples,"reference":"A","test":"B","r-library":str(o.library.resolve())}
prefix=["java","-jar",str(o.jar.resolve()),"dexseq","original"]
def run(c):
    name,expected,options,reason=c
    out=o.work/name
    vals=base|options|{"out":str(out)}
    cmd=prefix+[v for k,value in vals.items() for v in ("--"+k,value)]
    pr=subprocess.run(cmd,capture_output=True,text=True)
    status=json.loads((out/"analysis-status.json").read_text())
    assert pr.returncode==expected and status["exit_code"]==expected,(name,pr.returncode,pr.stderr[-500:])
    assert reason in pr.stderr and reason in (out/"WARNINGS.md").read_text(),(name,reason,pr.stderr[-500:])
    assert not any((out/file).exists() for file in ["results.tsv","per-gene.tsv","size-factors.tsv","usage.tsv","fractions.tsv","original"])
    return {"case":name,"expected_exit":expected,"actual_exit":pr.returncode,"clear_stderr":True,"scientific_outputs_admitted":False}
with ThreadPoolExecutor(max_workers=2) as ex:
    result=list(ex.map(run,cases))
old=o.work/"missing-counts"/"WARNINGS.md"
before=old.read_bytes()
pr=subprocess.run(prefix+["--out",str(old.parent)],capture_output=True)
assert pr.returncode==2 and old.read_bytes()==before
result.append(dict(case="existing-output",expected_exit=2,actual_exit=2,existing_bundle_unchanged=True))
o.receipt.write_text(json.dumps(dict(status="PASS",jar_sha256=hashlib.file_digest(o.jar.open("rb"),"sha256").hexdigest(),cases=result),indent=2)+"\n")
