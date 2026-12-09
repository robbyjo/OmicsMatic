"""Qualify the native and original commands on CEU chromosome 22.

Use inputs prepared with ceu_panel.py. Up to two profiles run concurrently in
distinct directories. The report includes every output's digest.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import itertools
import json
from pathlib import Path
import subprocess

from ceu_panel import checksum
from ceu_segments import check


def run_profile(args, profile):
    name,mode,gap=profile
    panel=args.panels/name
    haploid=(mode=="haploid")
    label=f"{name}-{mode}-{gap}"
    reports={}
    for engine,op in (("native","call"),("original","original")):
        dest=args.stage/(label+"-"+engine)
        invocation=[args.java,"-Xmx768m","-jar",str(args.jar),"germline2",op,
                    "--haps",str(panel/"study.haps"),"--sample",str(panel/"study.sample"),
                    "--map",str(args.panels/"chr22.map"),"--min-cm","1","--gaps",str(gap),
                    "--haploid",str(haploid).lower(),"--out",str(dest)]
        if engine=="original":
            invocation+=["--g2",str(args.g2)]
        with (args.stage/(label+"-"+engine+".log")).open("x") as log:
            subprocess.run(invocation,stdout=log,stderr=subprocess.STDOUT,check=True)
        reports[engine]=check(panel,dest/"segments.match",haploid,gap,1.0)
    return label,reports


def qualify(args):
    args.stage.mkdir()
    jar=checksum(args.jar)
    g2=checksum(args.g2)
    panels=json.loads((args.panels/"inputs.json").read_bytes())
    for name,row in panels["profiles"].items():
        for key,file in (("haps_sha256","study.haps"),("sample_sha256","study.sample")):
            if checksum(args.panels/name/file)!=row[key]:
                raise ValueError("Input differs from its prepared digest: "+name+"/"+file)
    profiles=itertools.product(("observed","copied","switch64","switch32"),("diploid","haploid"),(0,1))
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=dict(pool.map(lambda p:run_profile(args,p),profiles))
    if checksum(args.jar)!=jar or checksum(args.g2)!=g2:
        raise ValueError("Runtime changed during verification")
    return dict(status="PASS",jar_sha256=jar,upstream_g2_sha256=g2,
                scripts={n:checksum(Path(__file__).with_name(n)) for n in
                         ("ceu_sources.py","ceu_panel.py","ceu_segments.py","ceu_qualify.py")},
                inputs=panels,profiles=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","g2","panels","stage","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--java",default="java")
    args=p.parse_args()
    report=qualify(args)
    with args.out.open("x") as out:
        json.dump(report,out,indent=2)
        out.write("\n")
