"""Exercise the original post-fit classifier and genuine prepare parser on discriminating input boundaries."""
import argparse
import collections
import json
from pathlib import Path
import subprocess
from original_compare import compare, digest, table, run

CASES = {
    "unique_knee": [[.01,.01],[1e-3,1e-3],[1e-8,1e-8],[1e-5]],
    "tied_knee": [[.01,.01],[1e-4,1e-4],[1e-6,1e-6]],
    "all_zero_probability": [[0,0],[0]],
    "only_singletons": [[.01],[.002]],
    "zero_candidates": [[.01,.01]],
}


def execute(args):
    refs=args.refs.resolve()
    root=args.work.resolve()
    root.mkdir()
    h, data=table(refs/"published/reg_raw.chr1.test_set1.10k.and.MAPS2_pospoisson")
    h = h[1:]
    template=dict(zip(h,data[0][1:]))
    result={}
    command=Path(__file__).resolve().with_name("original_postfit.R")
    for case,groups in CASES.items():
        out=root/case
        out.mkdir()
        records=[]
        for j,grp in enumerate(groups):
            for k,prob in enumerate(grp):
                pos=100000+j*100000+k*10000
                records.append(dict(template,bin1_mid=pos,bin2_mid=pos+40000,count=11 if case=="zero_candidates" else 12,dist=4,
                                    ratio2=2,p_val_reg2=prob,fdr=1e-5))
        # Keep both original AND and XOR tables nonempty and preserve monotone position order in the AND half.
        manifest=[]
        for name,rr in [("and", records[:-1]),("xor", records[-1:])]:
            raw=out/f"reg_raw.chr1.edge.10k.{name}"
            text=" ".join(h)+"\n"+"".join(str(i)+" "+" ".join(str(r[k]) for k in h)+"\n" for i,r in enumerate(rr))
            raw.write_text(text)
            manifest.append("chr1\t"+name.upper()+"\t"+raw.name)
        (out/"fits.tsv").write_text("chromosome\tset\tpath\n"+"\n".join(manifest)+"\n")
        with (out/"postfit.log").open("xb") as f:
            rc=subprocess.run([args.rscript,str(command),str(refs/"source/MAPS_regression_and_peak_caller.r"),str(out)],
                              stdout=f,stderr=subprocess.STDOUT).returncode
        row=dict(original_exit=rc,complete_fitted_inputs=len(records))
        peak=out/"edge.10k.2.peaks"
        if peak.exists():
            cmd=[args.rscript,str(refs/"source/MAPS_peak_formatting.r"),str(out)+"/","edge.10k","2","10000"]
            with (out/"format.log").open("xb") as f:
                subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
            names,values=table(peak)
            row.update(candidates=len(values),types=dict(collections.Counter(r[names.index("ClusterType")] for r in values)),
                       reported_scores=[float(r[names.index("NegLog10P")]) for r in values])
        else:
            log=(out/"postfit.log").read_text()
            if case=="only_singletons":
                assert rc!=0 and "wrong sign" in log,log[-700:]
            elif case=="zero_candidates":
                assert rc==0 and "0 bin pairs" in log,log[-700:]
            else:raise ValueError(log[-900:])
        if args.jar:
            native=run(args.jar.resolve(),root,case+"-native","call-peaks",["--fits",out/"fits.tsv","--bin-size",10000],2 if case=="only_singletons" else 0)
            if peak.exists():
                row["peaks"]=compare(peak,native/"peaks.tsv")
                row["summary"]=compare(out/"summary.edge.10k.txt",native/"summary.tsv")
                row["bedpe"]=compare(out/"edge.10k.2.sig3Dinteractions.bedpe",native/"sig3Dinteractions.bedpe")
            else:
                assert (native/"WARNINGS.md").is_file() and not (native/"peaks.tsv").exists()
            row["native_exit"]=json.loads((native/"analysis-status.json").read_text())["exit_code"]
        result[case]=row
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for v in ["refs","work","out"]:
        p.add_argument("--"+v,required=True,type=Path)
    p.add_argument("--jar",type=Path)
    p.add_argument("--rscript",default="/usr/bin/Rscript")
    args=p.parse_args()
    res=execute(args)
    with args.out.open("x") as f:
        json.dump(dict(status="PASS",jar_sha256=digest(args.jar) if args.jar else None,cases=res),f,indent=2)
        f.write("\n")
