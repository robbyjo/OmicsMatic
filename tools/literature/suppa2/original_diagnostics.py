"""Exercise upstream NA/nan and actionable missing-runtime/input diagnostics using measured tutorial records."""
import argparse, hashlib, json, os, subprocess
from pathlib import Path
def main():
    ap=argparse.ArgumentParser();ap.add_argument("root",type=Path);ap.add_argument("jar",type=Path);ap.add_argument("--output",default="diagnostic-run");a=ap.parse_args()
    r=a.root.resolve();j=a.jar.resolve();d=r/a.output;d.mkdir(exist_ok=True);i=r/"inputs"
    zero=set()
    with (r/"direct/2.3/psi/events.tpm").open() as f:
        next(f)
        for line in f:
            k,*values=line.rstrip().split("\t")
            if all(v=="0.0" or v=="0" for v in values):zero.add(k)
    with (i/"chr11.ioe").open() as f:
        h=next(f);rows=[x.rstrip().split("\t") for x in f]
    zero_event=next(x for x in rows if x[2] in zero);zset=set(zero_event[-1].split(","))
    missing_event=next(x for x in rows if x[2] not in zero and not zset.intersection(x[-1].split(",")))
    target=set(missing_event[-1].split(","))|zset;omit=missing_event[3].split(",")[0]
    with (d/"subset.ioe").open("w") as f:f.write(h+"\t".join(zero_event)+"\n"+"\t".join(missing_event)+"\n")
    with (i/"iso_tpm_formatted.txt").open() as src,(d/"observed-minus-one.tsv").open("w") as dst:
        dst.write(next(src));dst.writelines(l for l in src if l.split("\t",1)[0] in target-{omit})
    source=Path.home()/".local/opt/omicsmatic/suppa2/2.3";env=dict(os.environ,PYTHONHASHSEED="0")
    with (d/"direct.log").open("wb") as log:
        subprocess.run([source/"bin/python","-B",source/"suppa.py","psiPerEvent","-i",d/"subset.ioe","-e",d/"observed-minus-one.tsv","-s","-o",d/"observed"],check=True,stdout=log,stderr=subprocess.STDOUT,env=env)
    cases={}
    def run(name,op,args,rc,needle=None):
        dest=d/name; p=subprocess.run(["java","-jar",j,"suppa2",op,*args,"--out",dest],capture_output=True,text=True)
        assert p.returncode==rc,(name,p.stderr)
        if needle:assert needle in p.stderr and needle in (dest/"WARNINGS.md").read_text(),name
        assert (dest/"original").exists()==(rc==0)
        cases[name]=dict(status=json.loads((dest/"analysis-status.json").read_text())["status"],code=rc)
        return dest
    dest=run("missing-transcript-and-zero","original-psi",["--ioe",d/"subset.ioe","--expression",d/"observed-minus-one.tsv","--save-tpm","true"],0,"missing values")
    for ext in ["psi","tpm"]:
        assert (dest/("original/events."+ext)).read_bytes()==(d/("observed."+ext)).read_bytes()
    t={line.strip().split("\t")[0]:line.strip().split("\t")[1:] for line in (d/"observed.psi").read_text().splitlines()[1:]}
    assert t[missing_event[2]]==["NA"]*6 and t[zero_event[2]]==["nan"]*6
    run("no-runtime","original-events",["--gtf",i/"chr11.gtf","--suppa",d/"missing/suppa.py"],3,"SKIP3.")
    run("no-input","original-events",["--gtf",d/"missing.gtf"],3,"SKIP3.")
    (d/"no-exons.gtf").write_text("# no exon features\n")
    run("no-exons","original-events",["--gtf",d/"no-exons.gtf"],2,"FAIL2.")
    run("invalid-option","original-events",["--gtf",i/"chr11.gtf","--boundary","X"],2,"FAIL2.")
    inv=dict(status="PASS",jar_sha256=hashlib.sha256(j.read_bytes()).hexdigest(),source_release="2.3",cases=cases,matched_original_NA=6,matched_original_nan=6,identical_source_files=2)
    (r/"ORIGINAL-DIAGNOSTICS.json").write_text(json.dumps(inv,indent=2)+"\n")
if __name__=="__main__":main()
