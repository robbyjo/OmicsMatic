"""Exercise distinct preflight skips and malformed-input / real-source run failures."""
import json,shutil,subprocess,sys
from pathlib import Path
from original_install import sha

def main(work,jar,tag,receipt=None):
    base=work/(tag+"-diagnostics")
    base.mkdir()
    valid=work/"large/cohort"
    def trio(prefix):
        for ext in ("bed","bim","fam"):
            shutil.copyfile(str(valid)+"."+ext,str(prefix)+"."+ext)
    corrupt=base/"short";trio(corrupt)
    with Path(str(corrupt)+".bed").open("r+b") as f: f.truncate(3)
    mixed=base/"mixed";trio(mixed)
    bim=Path(str(mixed)+".bim"); rows=[l.split() for l in bim.read_text().splitlines()]
    placed=[i for i,r in enumerate(rows) if int(r[3])>0];assert float(rows[placed[2]][2])>0
    for i in placed[:2]: rows[i][2]="0"
    bim.write_text("".join("\t".join(r)+"\n" for r in rows))
    cases={"missing-input":(base/"nonexistent",[],3,"Missing input"),"missing-binary":(valid,["--executable",str(base/"missing-IBIS")],3,"Could not execute"),
           "wrong-version":(valid,["--executable","/bin/true"],3,"release banner"),"truncated-bed":(corrupt,[],2,"BED magic/size"),
           "disabled-ibd2-threshold":(valid,["--min-markers2","180"],2,"require --ibd2 true"),
           "binary-and-gzip":(valid,["--binary","true","--gzip","true"],2,"cannot combine"),
           "mixed-map":(mixed,[],2,"IBIS returned"),"invalid-chromosome":(valid,["--chromosome","26"],2,"No samples or placed markers")}
    summary={}
    for name,(panel,flags,code,message) in cases.items():
        out=base/name
        p=subprocess.run(["java","-jar",str(jar),"ibis","original","--bfile",str(panel),"--out",str(out),*flags],
                         stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        (base/f"{name}.log").write_text(p.stdout)
        assert p.returncode==code,(name,p.stdout)
        assert message in (out/"WARNINGS.md").read_text() and message in p.stdout
        assert not (out/"original").exists() and not (out/"summary.tsv").exists() and (out/"diagnostics").is_dir()
        if name=="mixed-map":
            assert "some markers have non-zero genetic position" in (out/"diagnostics/external.log").read_text()
        summary[name]={"exit_code":code,"analysis_status":json.loads((out/"analysis-status.json").read_text())["status"],
                       "warning_in_stderr_and_file":True,"no_success_table":True,"diagnostics_retained":True}
    (receipt or work/"ORIGINAL-DIAGNOSTICS.json").write_text(json.dumps({"status":"PASS","jar_sha256":sha(jar),"cases":summary},indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3])
