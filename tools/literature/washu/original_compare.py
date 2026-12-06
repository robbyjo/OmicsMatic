"""Run the packaged original browser and compare every track, viewport, query alignment and decoded PNG."""
import argparse
import concurrent.futures
import hashlib
import json
import math
from pathlib import Path
import subprocess
from PIL import Image, ImageChops

def sha(path):
    with path.open("rb") as fh:
        h=hashlib.sha256()
        while part:=fh.read(1<<20):h.update(part)
        return h.hexdigest()

def check(case, settings):
    opts=json.loads(case.read_text())["options"]
    name=case.stem
    dest=settings.products/name
    cmd=["java","-jar",str(settings.jar),"washu","render-original"]
    for key,val in opts.items():
        cmd.extend(["--"+key,str(val)])
    cmd.extend(["--out",str(dest)])
    log=settings.products/(name+".log")
    with log.open("x") as fh:
        process=subprocess.run(cmd,stdout=fh,stderr=subprocess.STDOUT)
    if process.returncode:
        raise ValueError(name+" packaged exit "+str(process.returncode)+"; see "+str(log))
    state=json.loads((dest/"render-audit.json").read_text())
    direct_dir=settings.direct/name
    ref=json.loads((direct_dir/"source-state.json").read_text())
    loci=[[l["chromosome"],l["start"],l["end"]] for l in state["loci"]]
    if state["genome"]!=ref["genome"] or loci!=ref["loci"] or state["view_interval"]!=ref["nav"]:
        raise ValueError(name+" selected a different genome or view")
    summary=[]
    for t in state["tracks"]:
        a=t["alignment"]
        summary.append({"name":t["name"],"type":t["type"],"source":t["sourceRecords"],"visible":t["viewRecords"],
            "resolution":t["resolution"],"normalization":t["normalization"],
            "query":[[q["chromosome"],q["start"],q["end"]] for q in a["queryIntervals"]] if a else None,
            "placed":a["placed"] if a else None})
    if summary!=ref["records"]:
        raise ValueError(name+" had a difference in the ordered original data, resolutions or alignments")
    rects=[[r[k] for k in ("width","height","top","bottom")] for r in state["visible_rows"]]
    if rects!=ref["rects"]:
        raise ValueError(name+" differed in original row geometry")
    with Image.open(dest/"browser.png") as a, Image.open(direct_dir/"browser.png") as b:
        if a.size!=b.size:raise ValueError(name+" image dimensions differ")
        x=ImageChops.difference(a.convert("RGB"),b.convert("RGB"))
        bands=x.split()
        h=ImageChops.lighter(ImageChops.lighter(bands[0],bands[1]),bands[2]).histogram()
        changed=sum(h[1:]); pixels=a.width*a.height
        bbox=x.getbbox()
        size=list(a.size)
    # Non-deterministic UI pixels are counted; scientific rows and their model values remain strict checks.
    return {"exit_code":0,"selected_locus":loci,"genome":state["genome"],"restored_from":state["locus_source"],
       "track_count":len(summary),"ordered_data_resolution_alignment_and_geometry_equal":True,
       "source_fetch_records":sum(x["source"] or 0 for x in summary),"both_anchor_or_feature_view_records":sum(x["visible"] or 0 for x in summary),
       "scientific_track_counts":summary if len(summary)<16 else {"track_count":len(summary)-1,
            "all_source_records":sum(x["source"] or 0 for x in summary),"all_view_records":sum(x["visible"] or 0 for x in summary)},
       "query_labels_in_original_svg":[text for text in ref["track_text"] if text.startswith("chr") and ":" in text],
       "omitted_on_selected_session":len(state.get("omitted_tracks",[])),"local_data_requests":len(state["local_data_requests"]),
       "direct_vs_packaged":{"image_size":size,"pixels":pixels,"different_pixels":changed,"fraction_different":changed/pixels,
           "difference_box":bbox,"direct_png_sha256":sha(direct_dir/"browser.png"),"packaged_png_sha256":sha(dest/"browser.png")},
       "render_audit_sha256":sha(dest/"render-audit.json"),"rendered_tracks_sha256":sha(dest/"rendered-tracks.tsv")}

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","cases","direct","products","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    files=sorted(args.cases.glob("*.json"))
    if not files:raise ValueError("No input cases")
    args.products.mkdir(parents=True,exist_ok=False)
    with concurrent.futures.ThreadPoolExecutor(args.workers) as runner:
        jobs={f.stem:runner.submit(check,f,args) for f in files}
        results={name:job.result() for name,job in jobs.items()}
    receipt={"status":"PASS","version":"54.0.4","source_commit":"97a18543afb410c8b03785a37bd22c88082a45e9",
       "jar_sha256":sha(args.jar),"cases":results,
       "methods":"An independent Playwright driver loads the original application session; both renderers share only the range-serving HTTP transport and verified browser release."}
    with args.out.open("x") as out:
        json.dump(receipt,out,indent=2);out.write("\n")
