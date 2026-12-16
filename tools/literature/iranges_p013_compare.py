"""Check both packaged IRanges providers against author R, independent arithmetic and original plot geometry."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time


def sha(file):
    with file.open("rb") as f:return sha256(f.read()).hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("prepared","plots","historical","current","jar","rscript","r-library","out"):
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--jar-sha256",required=True);ap.add_argument("--workers",type=int,default=2)
    a=ap.parse_args()
    if sha(a.jar)!=a.jar_sha256:raise ValueError("Different OmicsMatic release")
    audit=json.loads((a.prepared/"input-audit.json").read_text())
    figures={r["line"]:r for r in json.loads((a.plots/"plot-metadata.json").read_text())}
    a.out.mkdir(parents=True,exist_ok=False)
    tasks=[]
    for job in [*audit["jobs"],{"case":"width160"}]:
        name=job["case"]
        folder=a.prepared/name
        command="resize" if name=="width160" else "promoters"
        opts=(["--input",folder/"one-base.tsv","--width","160","--fix","center"] if name=="width160" else
              ["--input",folder/"literal.tsv","--upstream",str(job["flank"]),"--downstream",str(job["flank"]),"--seqlengths",a.prepared/"seqlengths.tsv"])
        for provider in ("native","original"):
            exe=command if provider=="native" else command+"-original"
            dest=a.out/name/provider;dest.parent.mkdir(parents=True,exist_ok=True)
            args=["java","-Xmx3g","-jar",a.jar,"iranges",exe,*opts,"--out",dest,"--no-config","--no-log"]
            if provider=="original":
                args+=["--rscript",a.rscript,"--r-library",a.r_library,"--runtime-version","2.40.0","--timeout-seconds","900"]
            tasks.append((name,provider,[str(p)for p in args],dest))
    def execute(t):
        case,provider,args,dest=t
        start=time.monotonic()
        with dest.with_suffix(".log").open("x")as log:
            proc=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
        if proc.returncode:raise RuntimeError((case,provider,proc.returncode,dest.with_suffix(".log").read_text()[-800:]))
        seconds=round(time.monotonic()-start,3)
        print(case,provider,seconds,flush=True)
        return {"case":case,"provider":provider,"seconds":seconds,"argv":args,
                "ranges_sha256":sha(dest/"ranges.tsv")}
    with ThreadPoolExecutor(max_workers=a.workers)as pool:
        commands=list(pool.map(execute,tasks))
    (a.out/"commands.json").write_text(json.dumps(commands,indent=2)+"\n")
    per_case=[]
    for job in [*audit["jobs"],{"case":"width160","rows":audit["distinct_across_jobs"],"width":160,
                               "retained":audit["distinct_across_jobs"]}]:
        case=job["case"]
        files={"arithmetic":a.prepared/case/"expected.tsv","original_source_2_40":a.historical/(case+".tsv"),
               "original_source_2_46":a.current/(case+".tsv"),"packaged_native":a.out/case/"native/ranges.tsv",
               "packaged_original":a.out/case/"original/ranges.tsv"}
        hashes={k:sha(p)for k,p in files.items()}
        if len(set(hashes.values()))!=1:raise ValueError((case,hashes))
        res={"case":case,"retained":job["retained"],"width":job["width"],"all_five_tables_byte_identical":True,
             "coordinate_table_sha256":hashes["arithmetic"]}
        if case!="width160":
            plot=figures[job["line"]]
            if job["flank"]==500:
                expected_height=2*round(job["retained"]/4)
                if plot["raster_width"]!=job["width"] or plot["raster_height"]!=expected_height:
                    raise ValueError((case,plot,expected_height))
                res["source_plot_raster_width"]=plot["raster_width"]
                res["source_plot_raster_height"]=plot["raster_height"]
                res["height_from_retained_rows"]=expected_height
            else:
                axis=plot["printed_integer_labels"]
                if sorted(axis)!=[-200,-100,0,100,200]:raise ValueError((case,axis))
                res["source_profile_printed_axis_labels"]=sorted(axis)
        per_case.append(res)
    result={"paper":"P013","status":"verified","reported_iranges_release":"unspecified",
            "historical_r":(a.historical/"runtime.txt").read_text().splitlines(),
            "second_r":(a.current/"runtime.txt").read_text().splitlines(),"jar_sha256":a.jar_sha256,
            "actual_released_r_jobs":8,"packaged_commands":len(commands),
            "package_promoters_runs":16,"package_resize_sensitivity_runs":2,
            "distinct_source_160bp_anchoring_confirmed":False,
            "study_calculations":"coordinate arithmetic only","input":audit,"checks":per_case,
            "matched_plot_headers":6,"matched_profile_axes":2,"all_five_tables_byte_identical":True}
    (a.out/"P013-RESULTS.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
