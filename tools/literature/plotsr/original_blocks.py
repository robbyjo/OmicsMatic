"""Capture actual pre-drawing pandas rows, chromosome lines and Bézier paths from the original plotsr 1.0.0."""
import argparse
import concurrent.futures
import json
import os
from pathlib import Path
import subprocess
import sys

SR = ["--sr","col_lersyri.filtered.out","--sr","ler_cvisyri.filtered.out","--sr","cvi_erisyri.filtered.out","--genomes","genomes.txt"]
BED = ["--bp","col_ler.syri.bedpe","--genomes","genomes2.txt"]
CASES = {"whole":SR, "vertical":SR+["-v"], "itx":SR+["--itx"], "itx-vertical":SR+["--itx","-v"],
         "chromosomes":SR+["--chr","Chr3","--chr","Chr1"], "ordered":SR+["--chrord","reverse-order.txt"],
         "nosyn":SR+["--nosyn"], "noinv":SR+["--noinv"], "notr-nodup":SR+["--notr","--nodup"],
         "minsize":SR+["-s","100000"], "region":SR+["--reg","col-0:Chr3:6600000-10000000"],
         "reverse-region":SR+["--reg","eri:Chr3:6600000-10000000"],
         "region-rtr":SR+["--reg","col-0:Chr3:6600000-10000000","--rtr"],
         "ribbon":SR+["-R"], "bedpe":BED, "bedpe-itx":BED+["--itx"]}


class Captured(Exception):
    """Stop after real patches have been built."""


def capture(case, output):
    from plotsr.scripts import func, plotsr
    from unittest.mock import patch
    import matplotlib.pyplot as plt
    record={"case":case,"arguments":CASES[case]}
    original_axes=func.drawax
    original_sv=func.pltsv
    original_chrom=func.pltchrom
    def axes(ax,groups,lengths,*args,**kwargs):
        # The original has already filtered, propagated the region, joined ribbons
        # if requested, and normalized the direction of inverted queries here.
        caller=sys._getframe(1).f_locals
        record["order"]=list(caller["chrs"])
        record["groups"]={str(k):list(v) for k,v in groups.items()}
        record["genomes"]=[x[0] for x in lengths]
        record["lengths"]={str(k):{str(c):int(n) for c,n in size.items()} for k,size in lengths}
        records=[]
        for pair,(_,df) in enumerate(caller["alignments"],1):
            for row in df.itertuples():
                records.append([pair,lengths[pair-1][0],lengths[pair][0],row.achr,int(row.astart),int(row.aend),
                                row.bchr,int(row.bstart),int(row.bend),row.type])
        record["blocks"]=records
        return original_axes(ax,groups,lengths,*args,**kwargs)
    def chrom(ax,chrs,groups,lengths,vertical,spacing,genomes,cfg,itx,**kwargs):
        before=len(ax.collections)
        result=original_chrom(ax,chrs,groups,lengths,vertical,spacing,genomes,cfg,itx,**kwargs)
        added=list(ax.collections)[before:]
        if len(added)!=len(lengths)*len(chrs):raise ValueError("Unexpected original chromosome line count")
        record["chromosome_lines"]=[]
        for genome,(name,_) in enumerate(lengths):
            order=list(reversed(chrs)) if itx and vertical else list(chrs)
            for i,c in enumerate(order):
                seg=added[genome*len(chrs)+i].get_segments()
                if len(seg)!=1 or seg[0].shape!=(2,2):raise ValueError("Unexpected original LineCollection geometry")
                record["chromosome_lines"].append([name,groups[c][genome],seg[0].tolist()])
        return result
    def sv(ax,*args,**kwargs):
        begin=len(ax.patches)
        original_sv(ax,*args,**kwargs)
        patches=list(ax.patches)[begin:]
        if len(patches)!=len(record["blocks"]):raise ValueError("Original patch count differs from block count")
        record["paths"]=[p.get_path().vertices.tolist() for p in patches]
        raise Captured()
    try:
        with patch.object(func,"drawax",axes),patch.object(func,"pltchrom",chrom),patch.object(func,"pltsv",sv):
            plotsr.main([*CASES[case],"-b","agg","--lf",str(output.with_suffix(".log"))])
        raise AssertionError("Original did not reach the expected drawing boundary")
    except Captured:
        record["original_draw_status"]="PASS"
    except (Exception,SystemExit) as exc:
        if "blocks" not in record:
            raise
        record["original_draw_status"]="FAIL"
        record["original_draw_error"]=type(exc).__name__+": "+str(exc)
    finally:
        plt.close("all")
    output.write_text(json.dumps(record,separators=(",",":"))+"\n")


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--assets",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--case",choices=list(CASES));args=cli.parse_args()
    assets,out=args.assets.resolve(),args.out.resolve()
    if args.case:
        os.chdir(assets)
        capture(args.case,out/(args.case+".json"))
        return
    out.mkdir()
    # These trace-only controls use the two first public genomes and a reversed group order.
    files=(assets/"genomes.txt").read_text().splitlines()
    (assets/"genomes2.txt").write_text("\n".join([r for r in files if r and not r.startswith("#")][:2])+"\n")
    (assets/"reverse-order.txt").write_text("Chr5\nChr4\nChr3\nChr2\nChr1\n")
    def run(case):
        env=dict(os.environ,MPLBACKEND="Agg",PYTHONHASHSEED="0",OPENBLAS_NUM_THREADS="1")
        with (out/(case+".console")).open("w") as log:
            subprocess.run([sys.executable,str(Path(__file__).resolve()),"--assets",str(assets),"--out",str(out),"--case",case],
                           env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(run,CASES))


if __name__=="__main__":
    main()
