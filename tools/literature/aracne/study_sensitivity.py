"""Compare fixed MI thresholds with both implementations; these are uncalibrated diagnostics."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess


def main(a):
    root=a.output.resolve()
    root.mkdir()
    p=a.panel.resolve()
    j8=[str(a.java8.resolve()),"-Xmx1536m","-jar",str(a.jar.resolve())]
    cli=[str(a.java.resolve()),"-Xmx2048m","-jar",str(a.candidate.resolve()),"aracne-ap"]
    def dispatch(job):
        tag,flags=job
        with (root/(tag+".log")).open("xb") as f:
            subprocess.run(flags,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
    jobs=[]
    for tag,cut in (("zero",0.0),("moderate",0.04)):
        for dpi in ([False] if cut==0 else [False,True]):
            n=tag+("-dpi" if dpi else "-no-dpi")
            orig=root/("direct-"+n)
            orig.mkdir()
            # The upstream release takes a numeric MI cutoff only through this file, keyed by sample count
            # and the nominal p-value argument. These supplied absolute cutoffs have no significance claim.
            (orig/"miThreshold_p1E-8_samples242.txt").write_text(str(cut))
            jobs.append(("direct-"+n,j8+["-e",str(p/"expression.tsv"),"--tfs",str(p/"regulators.txt"),
                                         "-o",str(orig),"--pvalue","1E-8","--threads","1","--seed","1",
                                         "--nobootstrap"]+([] if dpi else ["--nodpi"])))
            jobs.append(("native-"+n,cli+["infer","--expression",str(p/"expression.tsv"),"--regulators",str(p/"regulators.txt"),
                                        "--mi-threshold",str(cut),"--out",str(root/("native-"+n))]+([] if dpi else ["--no-dpi"])))
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(dispatch,jobs))
    dispatch(("native-prune-original",cli+["dpi","--edges",str(root/"direct-moderate-no-dpi"/"nobootstrap_network.txt"),
                                    "--out",str(root/"native-prune-original")]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("panel","output","jar","java8","candidate","java"):
        p.add_argument("--"+key,type=Path,required=True)
    main(p.parse_args())
