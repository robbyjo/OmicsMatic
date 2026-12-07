"""Exercise CAVIAR's original executable and its data, version and eligibility boundaries."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ["jar","work"]:p.add_argument("--"+n,type=Path,required=True)
p.add_argument("--jar-sha256",required=True);a=p.parse_args();w=a.work.resolve();w.mkdir(exist_ok=False,parents=True)
with a.jar.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==a.jar_sha256
def short(file,text):
    f=w/file;f.write_text(text);return str(f)
z=short("two.z","A 2\nB 1\n");ld=short("two.ld","1 0\n0 1\n")
mini=["--z",z,"--ld",ld,"--alignment","raw"]
def probe(name,args,code,phrase,prior=None):
    out=prior or w/name;before=(out/"manifest.yaml").read_bytes() if prior else None
    result=subprocess.run(["java","-jar",str(a.jar.resolve()),"caviar","original",*args,"--out",str(out)],capture_output=True,text=True,
                          env=os.environ|{"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"})
    assert result.returncode==code,(name,result.returncode,result.stderr)
    if prior:
        assert code==2 and phrase in result.stderr and (out/"manifest.yaml").read_bytes()==before
        return dict(case=name,code=code,existing_bundle_preserved=True)
    status=json.loads((out/"analysis-status.json").read_bytes());text=(out/"WARNINGS.md").read_text()
    assert status["exit_code"]==code and phrase in text and phrase in result.stderr,(name,text)
    assert (out/"posterior.tsv").exists()==(code==0)
    return dict(case=name,code=code,status=status["status"],visible_action=True,published_result=(code==0))
r=[]
r.append(probe("exact-peak-boundary",mini+["--profile","p104"],0,"no independent variant axis"))
r.append(probe("missing-binary",mini+["--executable",str(w/"absent"/"CAVIAR")],3,"Cannot execute"))
r.append(probe("missing-input",["--z",str(w/"absent.z"),"--ld",ld,"--alignment","raw"],3,"Missing --z"))
r.append(probe("release-mismatch",mini+["--model-version","2.0","--executable",str(Path.home()/".local/opt/omicsmatic/caviar/2.2/bin/CAVIAR")],3,"advertise requested"))
r.append(probe("below-peak",["--z",short("low.z","A 1.99\nB -1\n"),"--ld",ld,"--alignment","raw","--profile","p104"],3,"required at least 2"))
r.append(probe("no-remaining-pair",["--z",short("zero.z","A 7\nB 0\n"),"--ld",ld,"--alignment","raw","--profile","p104"],3,"fewer than two"))
r.append(probe("invalid-dose-order",["--z",z,"--ld",short("order.ld","rsid A B\nB 1 0\nA 0 1\n"),"--alignment","ids"],2,"LD column order"))
r.append(probe("nonfinite-score",["--z",short("nan.z","A NaN\nB 1\n"),"--ld",ld,"--alignment","raw"],2,"Nonfinite"))
r.append(probe("nonsymmetric",["--z",z,"--ld",short("asym.ld","1 0.1\n0.2 1\n"),"--alignment","raw"],2,"Asymmetric"))
r.append(probe("duplicate-score",["--z",short("duplicate.z","A 5\nA -1\n"),"--ld",ld,"--alignment","raw"],2,"Duplicate variant ID"))
r.append(probe("paper-multicausal",mini+["--profile","p104","--max-causal","2"],2,"one causal variant"))
r.append(probe("original-bounds",mini+["--rho","1"],2,"cumulative"))
r.append(probe("existing-output",mini,2,"already exists",w/"exact-peak-boundary"))
out=dict(status="PASS",jar_sha256=a.jar_sha256,cases=r)
(w/"ADAPTER-DIAGNOSTICS.json").write_text(json.dumps(out,indent=2)+"\n");print(r)
