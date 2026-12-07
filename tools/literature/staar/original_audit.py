"""Check source vignette outputs and preserve verified quantitative results from the measured CEU experiment."""
import argparse
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import tarfile

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def retain(root,dest):
    dest.mkdir(exist_ok=True,parents=True)
    archive=dest/"STAAR-geuvadis-chr19-0.9.6-0.9.8.2-v1.tar.gz"
    files={}
    for v in ("0.9.6","0.9.8.2"):
        for model in ("geuvadis-gaussian","geuvadis-binomial","geuvadis-all-low-MAC","geuvadis-no-annotations"):
            for n in ("summary.json","null.rds","sets.rds"):
                files[f"{v}/{model}/{n}"]=root/"direct"/v/model/n
    if not archive.exists():
        part=archive.with_suffix(".part")
        with part.open("xb") as out,gzip.GzipFile(fileobj=out,mode="wb",mtime=0,filename="") as gz,tarfile.open(fileobj=gz,mode="w") as t:
            for n,p in files.items():
                data=p.read_bytes();item=tarfile.TarInfo(n);item.size=len(data);item.mode=0o600;t.addfile(item,io.BytesIO(data))
        part.chmod(0o600);part.replace(archive)
    with tarfile.open(archive) as t:
        if len(t.getmembers())!=len(files):raise ValueError("Stored scientific model inventory mismatch")
        for f in t.getmembers():
            if t.extractfile(f).read()!=files[f.name].read_bytes():raise ValueError("Private model archive mismatch")
    return dict(alias="$STAAR_RESULTS/"+archive.name,bytes=archive.stat().st_size,sha256=sha(archive),members=len(files),all_members_reverified=True)
def main(root,retained):
    historical=[]
    for model in ("unrelated","related"):
        rows=json.loads((root/"vignette-legacy-rng"/(model+"-printed.json")).read_text())
        if len(rows)!=77 or not all(x["within_displayed_rounding"] for x in rows):
            raise ValueError("Source-vignette mismatch")
        historical.append(dict(model=model,printed_values=len(rows),matched_to_printed_rounding=sum(x["within_displayed_rounding"] for x in rows),
            published_omnibus=rows[1]["printed"],computed_omnibus=rows[1]["current"],published_variants=int(rows[0]["printed"])))
    current=json.loads((root/"vignette-current/summary.json").read_text());modern=json.loads((root/"vignette-current/unrelated-printed.json").read_text())
    models=[]
    for ver in ("0.9.6","0.9.8.2"):
        models += [json.loads(p.read_text()) for p in sorted((root/"direct"/ver).glob("*/summary.json"))]
    if len(models)!=16:raise ValueError("Expected eight source analyses for each release")
    result=dict(status="PASS",historical_vignette=historical,modern_R_sampling_control=dict(
        variants=current["rare_variants"],omnibus=current["STAAR_O"],printed_cells_matching=sum(x["within_displayed_rounding"] for x in modern),
        printed_cells_compared=len(modern)),measured_input=json.loads((root/"inputs/geuvadis/summary.json").read_text()),
        small_pedigree=json.loads((root/"inputs/pedigree/summary.json").read_text()),
        original_simulation=json.loads((root/"inputs/vignette/summary.json").read_text()),
        direct_source_analyses=models,private_scientific_retention=retain(root,retained))
    return result
def comparisons(root, packaged):
    directory=root/packaged
    raw=[json.loads((root/("final-"+v+".json")).read_text()) for v in ("0.9.6","0.9.8.2")]
    digest=(directory/"artifact.sha256").read_text().strip()
    if any(r["status"]!="PASS" or r["jar_sha256"]!=digest or len(r["comparisons"])!=8 for r in raw):
        raise ValueError("Missing or mismatched final source comparison")
    rows=[s for release in raw for s in release["comparisons"]]
    sums={k:sum(s[k] for s in rows) for k in ("sets","strictly_identical_original_sets","variant_memberships","component_rows","table_numbers","original_object_numbers","null_values")}
    maxima={k:max(s[k] for s in rows) for k in ("max_table_abs","max_object_abs","max_null_abs","max_null_scaled")}
    return dict(status="PASS",jar_sha256=digest,runs=len(rows),totals=sums,maximum_differences=maxima,releases=raw)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--retained",type=Path,default=Path.home()/".local/share/omicsmatic/staar/geuvadis-chr19")
    p.add_argument("--comparisons",help="Read final-<release>.json and this packaged output directory to emit the final source comparison")
    a=p.parse_args()
    result=comparisons(a.root.resolve(),a.comparisons) if a.comparisons else main(a.root.resolve(),a.retained.expanduser())
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
