"""Check normal entry point diagnostics and protection of a prior accepted result."""
import argparse,hashlib,json,subprocess
from pathlib import Path

def digest(f):
    with f.open("rb") as s:return hashlib.file_digest(s,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--work",required=True,type=Path);p.add_argument("--jar",required=True,type=Path);p.add_argument("--result-dir",default="diagnostics");a=p.parse_args()
    root=a.work;d=root/a.result_dir;d.mkdir()
    source=root/"FIN/mapped";bad=d/"unreadable"
    for suf in (".fam",".bim"):bad.with_suffix(suf).hardlink_to(source.with_suffix(suf))
    bad.with_suffix(".bed").write_bytes(b"not a PLINK bed")
    array=d/"duplicate"
    for suf in (".bim",".bed"):array.with_suffix(suf).hardlink_to(source.with_suffix(suf))
    f=[r.split() for r in source.with_suffix(".fam").read_text().splitlines()]
    f[0][0]="family1";f[1][0]="family2";f[1][1]=f[0][1]
    array.with_suffix(".fam").write_text("".join(" ".join(r)+"\n" for r in f))
    existing=d/"existing";existing.mkdir();(existing/"marker").write_text("existing")
    tests=[
        ("missing",d/"absent",[],3,"SKIP3"),("size",bad,[],2,"BED size"),("mixed-map",root/"CEU/genotypes",[],2,"first two"),
        ("duplicate-ids",array,[],2,"Repeated sample"),("invalid-threshold",source,["--min-cm","-1"],2,"nonnegative"),
        ("large-panel",source,[],0,"sample slots 33"),("family-ids",array,["--family-ids","true","--min-cm","150"],0,"No between-person"),
        ("existing",source,[],2,"FAIL2")]
    rows=[]
    for name,pre,extra,code,txt in tests:
        out=existing if name=="existing" else d/(name+"-result")
        cmd=["java","-jar",str(a.jar),"ibis","detect","--bfile",str(pre),"--out",str(out)]+extra
        r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        assert r.returncode==code and txt in r.stdout,(name,r.returncode,r.stdout)
        assert (out/"segments.tsv").exists()==(code==0)
        if name=="existing":assert list(out.iterdir())==[out/"marker"] and (out/"marker").read_text()=="existing"
        else:assert (out/"manifest.yaml").is_file() and txt in (out/"WARNINGS.txt").read_text()
        rows.append(dict(case=name,exit_code=code,warning_observed=txt,outputs=code==0))
    (root/"NATIVE-DIAGNOSTICS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=digest(a.jar),cases=rows),indent=2)+"\n")
if __name__=="__main__":main()
