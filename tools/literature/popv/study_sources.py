"""Verify P093 primary software/data provenance and pin only reusable software/metadata."""
import argparse
import ast
import hashlib
import io
import json
from pathlib import Path
import tarfile
from urllib.parse import quote
from zipfile import ZipFile

import requests

REPRO="ca25e36b916c2b0b04380d7d9c93bb8a9fe95d26"
GITLINK="47b42f52e303d97e9bf16ba19787851cf44e1dc5"
ARCHIVE="e52a22962699c9e79337a3e6959ae271ee9ec3c3"
BASE="gs://fhs-data/joehanes/omicsmatic/references/popv/P093-study-v1/"
BOOKS={"lungAnn":"lung_models/lung_annotation/annotate_lung.ipynb",
       "lungFig":"lung_models/figure_2/1_figure2_lung.ipynb",
       "thymAnn":"thymus_models/thymus_annotation/annotate_thymus.ipynb",
       "thymFig":"thymus_models/figure4/figure4_thymus.ipynb","example":"tutorial.ipynb"}


def digest(b):
    return hashlib.sha256(b).hexdigest()


def gitblob(b):
    return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()


def source(stage):
    refs=stage/"refs"
    repro=json.loads((refs/"repro-tree.json").read_bytes());tree=json.loads((refs/"gitlink-tree.json").read_bytes())
    entries={v["path"]:v for v in tree["tree"]};rtree={v["path"]:v for v in repro["tree"]}
    assert repro["sha"]==REPRO and tree["sha"]==GITLINK and rtree["PopV"]["sha"]==GITLINK
    docs={}
    for name,p in BOOKS.items():
        data=(stage/"private"/(name+".ipynb")).read_bytes()
        assert gitblob(data)==rtree[p]["sha"]
        docs[p]=dict(git_blob=rtree[p]["sha"],sha256=digest(data),bytes=len(data))
    obtain="https://raw.githubusercontent.com/YosefLab/popV/"+GITLINK+"/"
    lic=refs/"gitlink/LICENSE"
    assert b"MIT License" in lic.read_bytes()
    env=(refs/"reproducibility.yml").read_bytes()
    assert gitblob(env)==rtree["reproducibility.yml"]["sha"] and b"popv==0.2.2" in env
    software=[p for p in sorted(entries) if (p.startswith("popv/") and p.endswith(".py")) or p in ("LICENSE","pyproject.toml","tests/core/test_models.py")]
    bundle=refs/"P093-popv-gitlink-source.tar"
    with tarfile.open(bundle,"w") as tar:
        for p in software:
            loc=refs/"gitlink"/p
            if not loc.exists():
                res=requests.get(obtain+p,timeout=30);res.raise_for_status();loc.write_bytes(res.content)
            data=loc.read_bytes();assert gitblob(data)==entries[p]["sha"]
            ti=tarfile.TarInfo(p);ti.size=len(data);ti.mode=0o644;ti.mtime=0;tar.addfile(ti,io.BytesIO(data))
    archives=[]
    for record,prefix in [(12561242,ARCHIVE),(12587267,REPRO)]:
        z=json.loads((refs/f"zenodo{record}.json").read_bytes());f=z["files"][0]
        part=requests.get(f["links"]["self"],headers={"Range":"bytes=-131072"},timeout=30)
        assert part.status_code==206 and part.headers["Content-Range"].endswith("/"+str(f["size"]))
        with ZipFile(io.BytesIO(part.content)) as zz:
            roots={x.split("/",1)[0] for x in zz.namelist()}
            assert len(roots)==1 and next(iter(roots)).endswith(prefix[:7])
            for n in ((["dataset/test/lca_subset.h5ad","dataset/test/ts_lung_subset.h5ad"]) if record==12561242 else []):
                import zlib
                member=zz.getinfo(next(iter(roots))+"/"+n);payload=(stage/"private"/Path(n).name).read_bytes()
                assert (member.file_size,member.CRC)==(len(payload),zlib.crc32(payload))
            archives.append(dict(doi=z["doi"],deposit_name=f["key"],source_commit=prefix,archive_bytes=f["size"],
                published_md5=f["checksum"],entries=len(zz.infolist()),license=z["metadata"]["license"]["id"],
                archive_directory_checked_with_HTTP_range=True,full_archive_downloaded=False))
    names=("compute_consensus","ontology_vote_onclass","ontology_parent_onclass")
    def functions(data):
        return {n.name:digest(ast.dump(n,include_attributes=False).encode()) for n in ast.parse(data).body if isinstance(n,ast.FunctionDef) and n.name in names}
    with ZipFile(refs/"popv-0.2.2-py3-none-any.whl") as w:
        wheel=functions(w.read("popv/annotation.py"))
    assert functions((refs/"gitlink/popv/annotation.py").read_bytes())==wheel
    assert b'version = "0.3.2"' in (refs/"gitlink/pyproject.toml").read_bytes()
    assert b'version = "0.4.2"' in (refs/"e52a2296-pyproject.toml").read_bytes()
    report=dict(status="PASS",primary="10.1038/s41588-024-01993-3",reproducibility_commit=REPRO,
        notebook_import_gitlink=GITLINK,notebook_gitlink_package_version="0.3.2",reproducibility_environment_popv="0.2.2",
        code_deposit_display_version="v0.9",code_deposit_pyproject_version="0.4.2",archives=archives,
        public_executed_notebooks=docs,three_voting_functions_ast_identical_between_wheel_and_gitlink=True,
        voting_function_ast_sha256=wheel,gitlink_software_archive_members=len(software),
        paper_gitlink_ontology_sha256=digest((refs/"gitlink/ontology/cl.obo").read_bytes()),
        deposited_reference_atlas="10.5281/zenodo.7587774",case_data="Original deposited lung test H5AD files matched both archive member CRC32s and sizes. The Figure 2 and Figure 3 notebooks contain executed outcome tables, and their queried full per-cell final H5ADs are referenced by local author paths.",
        subject_level_or_new_human_results_exported=False)
    (stage/"STUDY-SOURCES.json").write_text(json.dumps(report,indent=2)+"\n")
    return {**{f"zenodo{n}.json":f"https://zenodo.org/api/records/{n}" for n in (7587774,12561242,12587267)},
        "repro-tree.json":"https://api.github.com/repos/YosefLab/popv-reproducibility/git/trees/"+REPRO+"?recursive=1",
        "gitlink-tree.json":"https://api.github.com/repos/YosefLab/popV/git/trees/"+GITLINK+"?recursive=1",
        "reproducibility.yml":"https://raw.githubusercontent.com/YosefLab/popv-reproducibility/"+REPRO+"/reproducibility.yml",
        bundle.name:"Original MIT source members, verified against Git tree "+GITLINK}


def pin(stage,files):
    auth=requests.get("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token",headers={"Metadata-Flavor":"Google"},timeout=10)
    auth.raise_for_status();session=requests.Session();session.headers["Authorization"]="Bearer "+auth.json()["access_token"]
    result=[]
    for name,where in files.items():
        data=(stage/"refs"/name).read_bytes();uri=BASE+name;key=uri.split("/",3)[3]
        endpoint="https://storage.googleapis.com/storage/v1/b/fhs-data/o/"+quote(key,safe="")
        meta=session.get(endpoint,timeout=30)
        if meta.status_code==404:
            put=session.post("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o",params={"uploadType":"media","name":key,"ifGenerationMatch":0},headers={"Content-Type":"application/octet-stream"},data=data,timeout=60)
            if put.status_code!=412:put.raise_for_status()
            meta=session.get(endpoint,timeout=30)
        meta.raise_for_status();g=meta.json()["generation"];assert g.isdigit()
        full=session.get(endpoint,params={"alt":"media","generation":g},timeout=60);full.raise_for_status();assert full.content==data
        result.append(dict(file=name,source=where,uri=uri,generation=g,sha256=digest(data),bytes=len(data),complete_generation_readback=True,
                           restore=["gcloud","storage","cp",uri+"#"+g,name]))
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=result,scope="Only official public software, environment and repository metadata. Private source expression matrices and derived human calculations are held separately."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--pin",action="store_true");opt=p.parse_args()
    files=source(opt.stage)
    if opt.pin:pin(opt.stage,files)
