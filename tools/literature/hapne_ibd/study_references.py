"""Preserve only reusable, public-source P180 references and verify their exact storage generations."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import csv,hashlib,json
from pathlib import Path
import subprocess

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/hapne-ibd/P180-v1/"


def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def archive(entry):
    p,key,origin=entry;uri=PREFIX+key
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],capture_output=True,text=True)
    if cp.returncode and not any(k in cp.stderr.lower() for k in ["412","precondition","conditionnotmet"]):raise RuntimeError(cp.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    n=p.stat().st_size;h=sha(p);assert int(meta["size"])==n
    generation=str(meta["generation"]);full=uri+"#"+generation
    with subprocess.Popen(["gcloud","storage","cat",full],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==h and proc.wait()==0
    return dict(name=key,origin=origin,uri=uri,generation=generation,bytes=n,sha256=h,
                crc32c=meta.get("crc32c_hash",meta.get("crc32c")),complete_readback=True,
                restore=["gcloud","storage","cp",full,key.split("/")[-1]])


def main(root):
    phase=json.loads((root/"refs/STUDY-REFERENCES.json").read_bytes())
    existing=[x for x in phase["previously_pinned_publisher_files"] if "PMC11739871" in x["source_url"] and
              x["source_url"].rsplit("/",1)[-1] in ("mmc1.pdf","mmc2.xlsx","mmc3.xlsx")]
    assert len(existing)==3
    for x in existing:
        assert sha(root/x["source_url"].rsplit("/",1)[-1])==x["sha256"]
    genotypes=json.loads((root/"figshare-v1.json").read_bytes())
    rights=json.loads((root/"datacite-v1.json").read_bytes())["data"]["attributes"]["rightsList"]
    assert any(r.get("rightsIdentifier")=="cc-by-4.0" for r in rights) and not genotypes["is_embargoed"]
    refs=[(root/"figshare-v1.json","publisher/figshare-v1.json","https://api.figshare.com/v2/articles/27277578/versions/1"),
          (root/"datacite-v1.json","publisher/datacite-v1.json","https://api.datacite.org/dois/10.6084/m9.figshare.27277578.v1")]
    people=set()
    for keep in (root/"cohorts").glob("*/keep.tsv"):people.update(keep.read_text().splitlines()[1:])
    assert len(people)==36
    for chr_ in range(1,23):
        if chr_ in [1,4,15,22]:continue
        w=root/f"phase{chr_}";p=w/"public-reference-sites.bcf"
        panel=set(subprocess.check_output(["bcftools","query","-l",str(p)],text=True).splitlines())
        assert len(panel)==2504 and panel.isdisjoint(people)
        origin=json.loads((w/"stream.json").read_bytes());assert sha(p)==origin["selected_reference_sha256"]
        refs.append((p,f"phase3/chr{chr_}.selected.bcf",origin))
    with ThreadPoolExecutor(6) as pool:retained=list(pool.map(archive,refs))
    result=dict(status="PASS",all_new_generations_read_back=True,new_public_references=retained,existing_publisher_sources=existing,
                scope="Two public metadata records and 18 chromosome-specific 1000 Genomes Phase 3 GRCh37 reference VCF slices. Each slice has exactly 2,504 public Phase 3 donors and zero study participants. Original Armenian genotype files and generated Armenian haplotypes, IBD and participant-labelled outputs are held privately.",
                figshare_version=genotypes["doi"],figshare_api_license=genotypes["license"],datacite_rights=rights,
                figshare_files=[{k:f[k] for k in ("id","name","size","supplied_md5","download_url")} for f in genotypes["files"]],
                restore_notes="Restore existing historical and new reference generations as listed; bcftools index builds a CSI for the reduced BCFs. The four already phased chromosomes and the 36-person source have existing private restoration records. See the linked fineSTRUCTURE source receipts for map, SHAPEIT and earlier references.")
    (root/"STUDY-REFERENCES.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__);p.add_argument("root",type=Path)
    main(p.parse_args().root.resolve())
