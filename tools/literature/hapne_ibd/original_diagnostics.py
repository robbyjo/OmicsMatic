"""Run actionable input and runtime diagnostics through the packaged original commands."""
import argparse,json,os,subprocess
from pathlib import Path
from original_comparison import run,sha
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("jar",type=Path);args=a.parse_args();r=args.root.resolve();j=args.jar.resolve();d=r/("diag-"+sha(j)[:12]);d.mkdir(exist_ok=True)
    ref=r/"src/tests/files/const_test_ibd/IBD";files=sorted(ref.glob("*.hist"));assert len(files)==39
    for case in ["one-arm","zero","negative","different-edges"]:
        p=d/("input-"+case);p.mkdir(exist_ok=True)
        for i,src in enumerate(files):
            out=p/src.name
            if out.exists() or (case=="one-arm" and i>0):continue
            if case=="zero":out.write_text("\n".join("\t".join([*l.split()[:2],"0"]) for l in src.read_text().splitlines())+"\n")
            elif i==0 and case in ["negative","different-edges"]:
                rows=src.read_text().splitlines();f=rows[0].split();f[2 if case=="negative" else 0]="-1" if case=="negative" else "0.0049";rows[0]="\t".join(f);out.write_text("\n".join(rows)+"\n")
            else:os.symlink(src,out)
    segments=d/"invalid-segments";segments.mkdir(exist_ok=True)
    first=(r/"src/src/hapne/files/regions_grch37.txt").read_text().splitlines()[1].split("\t")[3]
    (segments/(first+".ibd.gz")).write_bytes(b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03")
    base=["java","-jar",j,"hapne-ibd"];rows=[]
    def invoke(label,op,code,flags):
        dest=d/label
        if not dest.exists():run([*base,op,*flags,"--out",dest],r,d/(label+".log"),code)
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"]==code
        assert (dest/"diagnostics").is_dir() and not (dest/"original").exists() and (dest/"WARNINGS.md").is_file()
        rows.append(dict(case=label,exit_code=code,visible_warning=True,partial_results_quarantined=True))
    for label,code in [("one-arm",3),("zero",3),("negative",2),("different-edges",2)]:
        invoke(label,"original",code,["--histograms",d/("input-"+label),"--sample-size",256])
    invoke("corrupt-gzip","original-hist",2,["--segments",segments,"--missing-regions","empty"])
    invoke("missing-shards","original-hist",3,["--segments",r/"src/tests/files/const_test_ibd/FastSMC","--cm-column",10])
    invoke("missing-interpreter","original",3,["--histograms",ref,"--sample-size",256,"--python",d/"missing-python"])
    invoke("input-directory","original",3,["--histograms",d/"absent","--sample-size",256])
    run([*base,"original","--histograms",ref,"--sample-size",256,"--out",d/"zero"],r,d/"existing-output.log",2)
    assert json.loads((d/"zero/analysis-status.json").read_text())["exit_code"]==3
    (r/"ORIGINAL-DIAGNOSTICS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=sha(j),checks=rows,existing_output_preserved=True),indent=2)+"\n")
if __name__=="__main__":main()
