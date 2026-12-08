"""Exercise packaged skip/failure states, original age behavior and prior output protection."""
import argparse,hashlib,json,subprocess
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--work",required=True,type=Path);p.add_argument("--jar",required=True,type=Path)
    a=p.parse_args();work=a.work;d=work/"diagnostics-final";d.mkdir()
    (d/"zero").mkdir();(d/"bad").mkdir()
    arms=d/"arms.tsv";arms.write_text("NAME\tLENGTH\nA\t50\nB\t50\n")
    for n in ("A","B"):
        (d/"zero"/(n+".ibd.hist")).write_text("0.02\t0.03\t0\n")
        (d/"bad"/(n+".ibd.hist")).write_text("0.02\t0.03\t2.5\n")
    bad=d/"non-increasing.tsv";bad.write_text("generation\tne_haploid\n0\t1000\n-1\t2000\n")
    (d/"existing").mkdir();guard=d/"existing"/"marker";guard.write_bytes(b"existing-analysis")
    base=dict(histograms=str(work/"FIN/HIST"),regions=str(work/"ref/four-arms.tsv"),history=str(work/"inputs/fin-map.tsv"),**{"sample-size":"99","filter-regions":"false"})
    cases=[
        ("missing",3,"predict",dict(histograms=str(d/"absent")),"SKIP3"),
        ("zero",3,"predict",dict(histograms=str(d/"zero"),regions=str(arms)),"No observed IBD"),
        ("outside",3,"predict",{"min-cm":"80","max-cm":"90"},"SKIP3"),
        ("malformed",2,"predict",dict(histograms=str(d/"bad"),regions=str(arms)),"FAIL2"),
        ("decreasing-epochs",2,"predict",dict(history=str(bad)),"FAIL2"),
        ("invalid-samples",2,"predict",{"sample-size":"0"},"positive diploid"),
        ("optimizer-budget",2,"fit-history",{"max-evaluations":"5","sigma2":".005"},"FAIL2"),
        ("ignored-ages",0,"predict",{"age-samples":str(work/"ref/CEU.keep")},"contemporaneous"),
        ("existing",2,"predict",{},"FAIL2")]
    rows=[]
    for name,code,op,options,expected in cases:
        target=d/name if name=="existing" else d/(name+"-result")
        cmd=["java","-jar",str(a.jar),"hapne-ibd",op]
        for k,v in dict(base,**options,out=str(target)).items():cmd+=["--"+k,v]
        r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        assert r.returncode==code and expected in r.stdout,(name,r.returncode,r.stdout)
        assert (target/"predictions.tsv").exists()==(code==0)
        if name=="existing":assert guard.read_bytes()==b"existing-analysis" and list(target.iterdir())==[guard]
        else:assert expected in (target/"WARNINGS.txt").read_text() and (target/"manifest.yaml").is_file()
        rows.append(dict(case=name,exit=code,evidence=expected,scientific_output_present=code==0))
    data=dict(status="PASS",jar_sha256=hashlib.file_digest(a.jar.open("rb"),"sha256").hexdigest(),cases=rows)
    (work/"MODEL-DIAGNOSTICS.json").write_text(json.dumps(data,indent=2)+"\n");print(len(rows),"passed")

if __name__=="__main__":main()
