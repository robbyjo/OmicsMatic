"""Check original plotsr warning/no-result handling through the direct and packaged entry points."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def run(args,cwd,log):
    with log.open("xb") as f:
        return subprocess.run(args,cwd=cwd,env=dict(os.environ,MPLBACKEND="Agg",OPENBLAS_NUM_THREADS="1"),stdout=f,stderr=subprocess.STDOUT).returncode


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for n in ("assets","python","jar","out"):cli.add_argument("--"+n,type=Path,required=True)
    a=cli.parse_args();assets=a.assets.resolve();out=a.out.resolve();out.mkdir()
    base=["--sr","col_lersyri.filtered.out","--sr","ler_cvisyri.filtered.out","--sr","cvi_erisyri.filtered.out","--genomes","genomes.txt"]
    results={}
    order=out/"invalid-order.txt";order.write_text("not-a-chromosome\n")
    modes={"invalid-order":["--chrord",str(order)],"missing-chromosome":["--chr","not-a-chromosome"],"warning-valid":["-S","0.9"],
           "literal-linux-font":["--markers","markers.bed","--reg","col-0:Chr3:6600000-10000000"]}
    for name,opts in modes.items():
        direct=out/(name+".pdf");ja=out/(name+"-package")
        directlog=out/(name+".direct-console");javalog=out/(name+".packaged-console")
        directrc=run([str(a.python.with_name("plotsr")),*base,*opts,"-b","agg","--lf",str(out/(name+".direct-log")),"-o",str(direct)],assets,directlog)
        javarc=run(["java","-jar",str(a.jar.resolve()),"plotsr","render","--python",str(a.python),*base,*opts,"--out",str(ja)],assets,javalog)
        published=(ja/"plot.pdf").is_file()
        warning=(ja/"WARNINGS.md").is_file()
        combined=javalog.read_text(errors="replace")
        if warning:combined+="\n"+(ja/"WARNINGS.md").read_text(errors="replace")
        if name=="invalid-order":
            if directrc!=0 or direct.exists() or javarc!=2 or published or not warning:raise ValueError(name)
        elif name=="warning-valid":
            if directrc or javarc or not direct.is_file() or not published or not warning:raise ValueError(name)
        elif directrc==0 or direct.exists() or javarc!=2 or published or not warning:raise ValueError(name)
        results[name]=dict(direct_exit=directrc,direct_figure=direct.is_file(),packaged_exit=javarc,packaged_figure=published,
                           packaged_warning_file=warning,packaged_console_warning=any(x in combined.upper() for x in ["WARNING","FAIL2","SKIP3"]))
    skip=out/"missing-runtime"
    rc=run(["java","-jar",str(a.jar.resolve()),"plotsr","render","--python",str(out/"missing-python"),*base,"--out",str(skip)],
           assets,out/"missing-runtime.console")
    if rc!=3 or (skip/"plot.pdf").is_file() or not (skip/"WARNINGS.md").is_file():raise ValueError("missing runtime")
    results["missing-runtime"]=dict(packaged_exit=rc,packaged_figure=False,packaged_warning_file=True)
    (out/"ORIGINAL-DIAGNOSTICS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=hashlib.sha256(a.jar.read_bytes()).hexdigest(),
           cases=results),indent=2)+"\n")


if __name__=="__main__":
    main()
