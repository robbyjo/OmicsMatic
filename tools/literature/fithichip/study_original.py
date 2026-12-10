"""Run the unmodified pre-publication FitHiChIP pipeline on the two measured P013 region matrices."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

COMMIT="0ea1ac21be870908c672316ffbb630189dc6fae2"
PEAKS={"OCT4":"OSKM48hrOCT4_peaks.broadPeak","SOX2":"OSKM48hrSOX2_peaks.broadPeak",
       "KLF4":"OSKM48hrKLF4_peaks.broadPeak","combined":"OSKM48hrallOSKM_merge.broadPeak"}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["source","bin","r-library","panel","out"]:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--peaks",nargs="+",choices=list(PEAKS),default=["OCT4"])
    p.add_argument("--workers",type=int,default=2)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    template=(a.source/"configfile_BiasCorrection_CoverageBias").read_text()
    env=dict(os.environ,PATH=str(a.bin)+os.pathsep+os.environ["PATH"],R_LIBS_USER=str(a.r_library),
             OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",LC_ALL="C")
    def one(task):
        condition,peak=task
        work=(a.out/(condition+"-"+peak)).resolve()
        work.mkdir()
        source=(a.panel/condition).resolve()
        conf={"ValidPairs":"","COOL":str(source/"source.mcool"),"BINSIZE":"1000","LowDistThr":"1000","UppDistThr":"2000000",
              "IntType":"5","PeakFile":str((a.panel/"peaks"/PEAKS[peak]).resolve()),"ChrSizeFile":str(source/"chrom.sizes"),
              "QVALUE":"0.01","UseP2PBackgrnd":"0","BiasType":"1","MergeInt":"1","OutDir":str(work/"results")}
        lines=[]
        for l in template.splitlines():
            k,sep,v=l.partition("=")
            lines.append(k+"="+conf[k] if sep and k in conf else l)
        cfg=work/"config.txt";cfg.write_text("\n".join(lines)+"\n")
        start=time.monotonic()
        with (work/"run.log").open("w") as logger:
            cp=subprocess.run(["bash",str((a.source/"FitHiChIP_HiCPro.sh").resolve()),"-C",str(cfg)],cwd=work,
                              env=env,stdout=logger,stderr=subprocess.STDOUT)
        files=sorted(str(f.relative_to(work)) for f in (work/"results").rglob("*") if f.is_file())
        details={"condition":condition,"peak":peak,"config":conf,"returncode":cp.returncode,
                 "elapsed_seconds":time.monotonic()-start,"output_paths":files}
        full=list((work/"results").rglob("FitHiChIP.interactions_FitHiC.bed"))
        foregrounds={p.relative_to(work/"results").parts[0].split("_")[1]:p for p in full}
        all_types={"Peak2Peak","Peak2NonPeak","Peak2ALL","ALL2ALL"}
        log=(work/"run.log").read_text(errors="replace")
        missing=sorted(all_types-set(foregrounds))
        known_spline="smoothing parameter value too small" in log and "Execution halted" in log
        details.update(completed_foregrounds=sorted(foregrounds),missing_foregrounds=missing,
                       status="PARTIAL_UPSTREAM_SPLINE_FAILURE" if missing and known_spline else "PASS")
        (work/"run.json").write_text(json.dumps(details,indent=2)+"\n")
        incomplete=any(not (path.parent/"FitHiChIP.interactions_FitHiC_Q0.01.bed").is_file() or
                       not (path.parent/"Merge_Nearby_Interactions"/"FitHiChIP.interactions_FitHiC_Q0.01_MergeNearContacts.bed").is_file()
                       for path in full)
        if cp.returncode or not full or incomplete or (missing and not known_spline) or (not missing and "Execution halted" in log):
            raise RuntimeError(f"Inspect upstream log {work/'run.log'}")
    with ThreadPoolExecutor(a.workers) as ex:
        list(ex.map(one,[(s,k) for k in a.peaks for s in ["MEF","mESC"]]))


if __name__=="__main__":main()
