"""Check unavailable, invalid and no-result boundaries of the packaged original browser."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

def sha(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh,"sha256").hexdigest()

def run(args):
    work=args.work
    work.mkdir(exist_ok=False,parents=True)
    for name in ("no-runtime","data"):
        (work/name).mkdir()
    hub=work/"ruler.json"
    hub.write_text(json.dumps([{"type":"ruler","name":"Ruler"}]))
    old=work/"hg19-session.json"
    old.write_text(json.dumps({"genomeName":"hg19","displayRegion":"chr22:22000001-23000000","tracks":[{"name":"Ruler","type":"ruler"}]}))
    bad=work/"bad.tsv"
    bad.write_text("track_index\n2\n")
    absent=work/"missing.json"
    absent.write_text(json.dumps([{"type":"hic","name":"Missing library","url":"restore.hic"}]))
    unbound=work/"external.json"
    unbound.write_text(json.dumps([{"type":"bigwig","name":"Released signal","url":"https://example.org/signal.bw"}]))
    corrupt=work/"corrupt.json"
    (work/"data"/"bad.bed.gz").write_bytes(b"not a tabix data archive")
    (work/"data"/"bad.bed.gz.tbi").write_bytes(b"not a tabix index")
    corrupt.write_text(json.dumps([{"type":"categorical","name":"Bad index","url":"bad.bed.gz"}]))
    base=["--genome","hg19","--region","chr22:22000001-23000000"]
    cases={
       "missing_browser":(["--hub",str(hub),*base],work/"no-runtime",3,"runtime"),
       "missing_local_track":(["--hub",str(absent),*base],args.runtime,3,"Restore"),
       "unrestored_remote_track":(["--hub",str(unbound),*base],args.runtime,3,"--url-map"),
       "mismatched_saved_genome":(["--session",str(old),"--genome","hg38"],args.runtime,2,"genome"),
       "invalid_selected_index":(["--session",str(old),"--select-tracks",str(bad)],args.runtime,2,"indices"),
       "invalid_actual_tabix":(["--hub",str(corrupt),*base,"--track-root",str(work/"data")],args.runtime,2,"data-source"),
    }
    records={}
    for name,(options,rt,expected,diagnosis) in cases.items():
        dest=work/name if name!="missing_browser" else work/"missing-browser-result"
        cmd=["java","-jar",str(args.jar),"washu","render-original","--runtime-dir",str(rt),*options,"--out",str(dest)]
        q=subprocess.run(cmd,text=True,capture_output=True)
        text=q.stdout+q.stderr
        for f in dest.glob("*") if dest.exists() else []:
            if f.is_file() and f.stat().st_size<100000 and f.suffix in {".log",".txt",".md",".yaml",".json"}:
                text+="\n"+f.read_text(errors="replace")
        if q.returncode!=expected or diagnosis.lower() not in text.lower() or (dest/"browser.png").exists():
            raise ValueError(name+" did not preserve its expected diagnosis: "+text[-500:])
        records[name]={"exit":q.returncode,"reported_diagnosis":diagnosis,"scientific_png_published":False}
    # A full session ledger can include a locally unrestored file outside the explicit selection.
    fullmap=work/"all-urls.tsv"
    fullmap.write_text("url\tpath\nhttps://example.org/unselected.bw\tnot-downloaded.bw\n")
    selected=work/"selected.tsv"
    selected.write_text("track_index\n1\n")
    saved=work/"two-track-session.json"
    saved.write_text(json.dumps({"genomeName":"hg19","displayRegion":"chr22:22000001-23000000",
                                 "isShowingNavigator":True,"tracks":[{"type":"ruler","name":"Ruler"},
                                 {"type":"bigwig","name":"Archived outside subset","url":"https://example.org/unselected.bw"}]}))
    for index,expected in [(1,0),(2,3)]:
        selected.write_text("track_index\n"+str(index)+"\n")
        dest=work/("ledger-"+str(index))
        cmd=["java","-jar",str(args.jar),"washu","render-original","--runtime-dir",str(args.runtime),
             "--session",str(saved),"--select-tracks",str(selected),"--url-map",str(fullmap),
             "--track-root",str(work/"data"),"--out",str(dest)]
        q=subprocess.run(cmd,capture_output=True,text=True)
        if q.returncode!=expected or (dest/"browser.png").is_file()!=(expected==0):
            raise ValueError("Full-map status differs at index "+str(index)+": "+q.stderr[-300:])
        rec={"exit":q.returncode,"scientific_png_published":expected==0}
        if expected==0:
            audit=json.loads((dest/"render-audit.json").read_text())
            if len(audit["tracks"])!=1 or len(audit["omitted_tracks"])!=1:raise ValueError("Subset accounting differs")
            rec.update({"retained":1,"omitted":1})
        records["missing_unselected_mapped_file" if index==1 else "missing_selected_mapped_file"]=rec
    return {"status":"PASS","jar_sha256":sha(args.jar),"cases":records}

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("jar","runtime","work","out"):
        p.add_argument("--"+field,required=True,type=Path)
    a=p.parse_args();a.out.write_text(json.dumps(run(a),indent=2)+"\n")
