"""Preserve complete measured calls and input panels privately with source-generation restoration."""
import argparse,hashlib,json,os,tarfile
from pathlib import Path

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--work",type=Path,required=True);p.add_argument("--private",type=Path,required=True);a=p.parse_args()
    root=a.work.resolve();d=a.private.resolve();d.mkdir(exist_ok=True,parents=True);os.chmod(d,0o700);assert not d.is_relative_to(root)
    sources=[]
    for ref in json.loads((root/"MODEL-REFERENCES.json").read_text())["references"]:
        f=root/"refs"/ref["file"]
        if f.exists():
            assert f.stat().st_size==ref["bytes"] and sha(f)==ref["source_sha256"];sources.append(ref)
    assert len(sources)==3
    (root/"NATIVE-REFERENCES.json").write_text(json.dumps(dict(status="PASS",fully_restored_generations=3,bytes=sum(r["bytes"] for r in sources),references=sources,additional_provenance="The original-workflow qualification retains the separate Armenian array; P078 has its own ancient genotype sources."),indent=2)+"\n")
    files=set()
    for panel in ("CEU","FIN","armenian","controlled-segments"):
        for ex in ("*.bed","*.bim","*.fam"):files.update((root/panel).glob(ex))
    for pat in ("direct/*/ibis.seg","direct/*/ibis.hbd","verified-original/*/ibis.seg","verified-original/*/ibis.hbd","public-script/*/segments.tsv","public-script/*/hbd.tsv","public-script/*/summary.json","packaged/*/segments.tsv","packaged/*/hbd.tsv","native-cases.json","NATIVE-ORDER-CONTROL.json","NATIVE-COMPARISON.json","tiles/*/source-discrepancy.json"):
        files.update(root.glob(pat))
    for name in ("both-early","crossing-32","both-upper","two-alone"):
        for ext in ("seg","hbd"):files.update(root.glob("tiles/*/"+name+"/direct/*/ibis."+ext))
    assert len(files)>50
    hashes={f.relative_to(root).as_posix():sha(f) for ex in ("seg","hbd") for f in root.glob("tiles/*/[0-9]*-[0-9]*/direct/*/ibis."+ex)}
    digests=root/"tile-original-sha256.json";digests.write_text(json.dumps(hashes,indent=2)+"\n");files.add(digests)
    bundle=d/"measured-ibis-results.tar.gz";inventory={}
    with tarfile.open(bundle,"x:gz",compresslevel=5) as tar:
        for f in sorted(files):
            assert f.is_file() and not f.is_symlink()
            key=f.relative_to(root).as_posix();inventory[key]=[f.stat().st_size,sha(f)];tar.add(f,arcname=key,recursive=False)
    seen=set()
    with tarfile.open(bundle) as tar:
        for m in tar:
            assert m.isfile() and m.name not in seen
            assert inventory[m.name]==[m.size,hashlib.file_digest(tar.extractfile(m),"sha256").hexdigest()]
            seen.add(m.name)
    assert seen==set(inventory)
    (d/"restoration.json").write_text(json.dumps(inventory,indent=2)+"\n")
    rc=dict(status="PASS",private_results=len(files),scientific_bytes=sum(x[0] for x in inventory.values()),compressed_bytes=bundle.stat().st_size,all_members_reread=True,source_tile_output_hashes=len(hashes),scope="Full measured PLINK inputs, original and Java calls, exhaustive source-tile aggregates, controlled genotype panels, FAM reorder findings and per-tile output hashes.")
    (root/"NATIVE-RETENTION.json").write_text(json.dumps(rc,indent=2)+"\n");print(json.dumps(rc))

if __name__=="__main__":main()
