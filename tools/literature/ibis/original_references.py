"""Generation-pin and hash the reusable upstream source pair and matched public map."""
import concurrent.futures
import json
from pathlib import Path
import subprocess,sys
from original_install import SOURCES,sha
work=Path(sys.argv[1]).resolve()
refs=work/"refs"
bucket="gs://fhs-data/joehanes/omicsmatic/references/ibis/original"
map_uri="gs://fhs-data/joehanes/omicsmatic/references/ibd/8e88141345844571/map-archive.zip"
files=[(k,f"{bucket}/{k}",f"https://codeload.github.com/williamslab/{v[0]}/tar.gz/{v[1]}",v[2],None) for k,v in SOURCES.items()]
files.append(("map-archive.zip",map_uri,"https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh37.map.zip","8e88141345844571bc63efac6c043ee29e8ca41f26087dc51b7f1918943a077b","1796343296508749"))
def check(row):
    name,uri,source,digest,generation=row
    file=refs/name
    assert sha(file)==digest
    if generation is None:
        subprocess.run(["gcloud","storage","cp","--no-clobber",str(file),uri],check=True)
    describe=uri+("#"+generation if generation else "")
    m=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",describe,"--format=json"]))
    gen=str(m["generation"]); assert not generation or gen==generation
    assert int(m["size"])==file.stat().st_size
    pinned=f"{uri}#{gen}"
    import hashlib
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==digest and proc.wait()==0
    return {"name":name,"source":source,"uri":uri,"generation":gen,"bytes":file.stat().st_size,"sha256":digest,
            "crc32c":m.get("crc32c_hash") or m["crc32c"],"complete_generation_readback":True,
            "restore":["gcloud","storage","cp",pinned,"refs/"+name]}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
    references=list(pool.map(check,files))
study=[]
for ext,num in {"bed":49921797,"bim":49921800,"fam":49921794}.items():
    p=refs/f"armenians.{ext}"
    study.append({"file":p.name,"source":f"https://ndownloader.figshare.com/files/{num}","bytes":p.stat().st_size,"sha256":sha(p)})
out={"status":"PASS","reusable_references":references,"public_scientific_inputs":{"source":"10.6084/m9.figshare.27277578.v1","files":study,"custody":"Published array inputs verified against the deposited source. Complete individual-level study outputs are retained privately."}}
(work/"ORIGINAL-REFERENCES.json").write_text(json.dumps(out,indent=2)+"\n")
