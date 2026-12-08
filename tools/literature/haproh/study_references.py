"""Restore and verify the complete author-distributed phased 1240k reference and study supplements."""
import argparse, hashlib, importlib.util, json, shutil, tarfile
from pathlib import Path, PurePosixPath
import requests

ARCHIVE="1000g1240khdf5.tar.gz"
SOURCE="https://zenodo.org/api/records/4992532/files/"+ARCHIVE+"/content"
MEMBERS={f"chr{i}.hdf5" for i in range(1,23)}|{"meta_df_all.csv"}
BASE="gs://fhs-data/joehanes/omicsmatic/references/"
SUPPLEMENTS={
 "shimao.xlsx":("41586_2025_9799_MOESM3_ESM.xlsx","PMC12711557.1","ancibd/P071-public-inputs-v1","1796444428864485"),
 "refs/ranis-supp-1.pdf":("41586_2024_8420_MOESM1_ESM.pdf","PMC11839475.1","kin/published-supplements-v1","1796545223610986")}
def digest(p,alg="sha256"):
    with p.open("rb") as f:return hashlib.file_digest(f,alg).hexdigest()
def prepare(stage):
    refs=stage/"refs";refs.mkdir(parents=True,exist_ok=True)
    archive=refs/ARCHIVE
    if not archive.exists():
        with requests.get(SOURCE,stream=True,timeout=180) as r, archive.open("xb") as out:
            r.raise_for_status()
            for block in r.iter_content(4<<20):out.write(block)
    assert archive.stat().st_size==912002741 and digest(archive,"md5")=="77f84e9ebf2caab5dbc5e6b6a6f28616"
    folder=refs/"all1240";folder.mkdir(mode=0o700,exist_ok=True);members={}
    with tarfile.open(archive,"r|gz") as stream:
        for v in stream:
            n=PurePosixPath(v.name)
            if n.parent!=PurePosixPath("1000g1240khdf5/all1240") or not v.isfile():continue
            assert n.name in MEMBERS and n.name not in members
            target=folder/n.name;src=stream.extractfile(v)
            if target.exists():
                assert digest(target)==hashlib.file_digest(src,"sha256").hexdigest()
            else:
                with target.open("xb") as out:shutil.copyfileobj(src,out,4<<20)
            assert target.stat().st_size==v.size
            members[n.name]=dict(bytes=v.size,sha256=digest(target))
    assert members.keys()==MEMBERS
    return members
def verify(stage,helper,existing=None):
    spec=importlib.util.spec_from_file_location("gcs",helper);gcs=importlib.util.module_from_spec(spec);spec.loader.exec_module(gcs)
    members=prepare(stage)
    g=existing["objects"][0]["generation"] if existing else None
    refs=[gcs.pin(gcs.session(),stage,BASE+"haproh/zenodo-4992532/"+ARCHIVE,"refs/"+ARCHIVE,SOURCE,
        "Ringbauer et al., Data for hapROH (Zenodo 4992532), original 1000 Genomes 1240K HDF5 archive.",g)]
    for local,(name,pmc,prefix,g) in SUPPLEMENTS.items():
        refs.append(gcs.pin(gcs.session(),stage,BASE+prefix+"/"+name,local,"https://pmc-oa-opendata.s3.amazonaws.com/"+pmc+"/"+name,
                            "Unmodified publisher supplement for the P025 or P071 study.",g))
    return dict(status="PASS",objects=refs,reference_members=members,source_archive_md5="77f84e9ebf2caab5dbc5e6b6a6f28616",
        reference_selection="22 autosomal HDF5s and metadata, verified against the exact archive members. The original archive also contains X chromosome files.",
        restore="Restore the exact archived generation, then run the prepare operation and check the reference_members hashes.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=["prepare","verify"]);p.add_argument("stage",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--gcs-helper",type=Path,default=Path(__file__).resolve().parent.parent/"ciri/study_references.py")
    a=p.parse_args()
    if a.mode=="prepare":prepare(a.stage)
    else:
        r=verify(a.stage,a.gcs_helper)
        with a.out.open("x") as out:json.dump(r,out,indent=2);out.write("\n")
