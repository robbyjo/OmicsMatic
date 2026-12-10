"""Restore P032's two public spectral-count tables, sample designs and release provenance."""
import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
from collections import Counter
from pathlib import Path
from urllib.request import urlopen
from urllib.error import URLError
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

JOURNAL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11754113.1/41586_2024_8314_MOESM3_ESM.zip"
ZENODO = "https://zenodo.org/api/records/13924126/files/"
PRIDE = "https://ftp.ebi.ac.uk/pride/data/archive/2024/12/PXD056255/"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/saintexpress/p032-spectral-count-v1/p032-public-sources.zip"
TABLES = {
    "journal.xlsx": (JOURNAL, "supplement.zip", "2023-10-17819C-s3/2023-10-17819C-S4_MED12_IP-MS_SAINT_results.xlsx",
                     "7bcea83727dca473a5acc61622c979881f249ff65c103c19e66d1a415060ab5c"),
    "zenodo.xlsx": (ZENODO+"data_tables.zip/content","data_tables.zip","data_tables/S15_MED12_IP-MS_SAINT_results.xlsx",
                     "b7df87ea543fcdcd599dfa1cd500b6dada51eb30750b136e90cbf88c8f4d4ca4"),
}
ARCHIVES = {"data_tables.zip":"886ed0fea0b9dc0625355c2e4928077c",
            "Main_figure_scripts.zip":"0ca75ecbfa843292417ac911cdd5b7db",
            "Statistical_analyses.zip":"427a9255f7df3a662e4d59604ba6bb8a"}
DESIGNS = ("2024-09-21-sdrf-2.sdrf.txt","PXD056255_community_annotated.sdrf.tsv")


def sha(b):
    return hashlib.sha256(b).hexdigest()


def immutable(path, data):
    if path.exists():
        if path.read_bytes()!=data:
            raise ValueError("Existing file differs: "+str(path))
    else:
        path.write_bytes(data)


def fetch(path,url):
    if not path.exists():
        with urlopen(url,timeout=180) as response:
            immutable(path,response.read())
    return path.read_bytes()


def command(*args, **kw):
    return subprocess.run(["gcloud","storage",*args],check=True,capture_output=True,**kw).stdout


def collect(stage, mirror):
    stage.mkdir(parents=True,exist_ok=True)
    members,archives,scripts = {},{},{}
    for dest,(url,name,member,h) in TABLES.items():
        source=fetch(stage/name,url)
        if name in ARCHIVES:
            assert hashlib.md5(source).hexdigest()==ARCHIVES[name]
        with ZipFile(io.BytesIO(source)) as z:
            data=z.read(member)
        assert sha(data)==h
        immutable(stage/dest,data)
        archives[name]=dict(url=url,bytes=len(source),sha256=sha(source))
        members[dest]=dict(source=url,member=member,sha256=h,bytes=len(data))
    for name in DESIGNS:
        url=PRIDE+name
        try:
            data=fetch(stage/name,url)
        except (URLError, TimeoutError):
            url=url.replace("https://ftp.ebi.ac.uk/","ftp://ftp.pride.ebi.ac.uk/")
            data=fetch(stage/name,url)
        assert sha(data)=={"2024-09-21-sdrf-2.sdrf.txt":"26d8ddb4d237fc7b709a3222b5ff160531d0ddcf66f87a17ebfcdd6e38f0ed3c",
                           "PXD056255_community_annotated.sdrf.tsv":"6f354e0ef194f299ed955eb60967e760729180f9b6ed80eb2debeb9eb353c14e"}[name]
        design=list(csv.DictReader(io.StringIO(data.decode()),delimiter="\t"))
        groups=Counter((r["characteristics[phenotype]"],r["factor value[phenotype]"]) for r in design)
        assert len(design)==12 and sorted(groups.values())==[3,3,3,3]
        assert len({r["comment[data file]"] for r in design})==12
        members[name]=dict(source=url,sha256=sha(data),bytes=len(data),samples=12,
                           condition_groups={a+" / "+b:n for (a,b),n in sorted(groups.items())})
    for name in ("Main_figure_scripts.zip","Statistical_analyses.zip"):
        url=ZENODO+name+"/content"
        data=fetch(stage/name,url)
        assert hashlib.md5(data).hexdigest()==ARCHIVES[name]
        with ZipFile(io.BytesIO(data)) as z:
            files=[p for p in z.namelist() if not p.startswith("__") and p.lower().endswith((".r",".rmd",".py",".sh",".ipynb"))]
            hits=[p for p in files if re.search(rb"\b(?:SAINT(?:express(?:-spc)?)?|BFDR|ctrlCounts|SaintScore|AvgP|IgG_R|IgG_S)\b",z.read(p),re.I)]
        archives[name]=dict(url=url,bytes=len(data),sha256=sha(data))
        scripts[name]=dict(code_files=len(files),scoring_keyword_files=hits)
    mem=io.BytesIO()
    with ZipFile(mem,"w") as z:
        for name in sorted(members):
            info=ZipInfo(name,(1980,1,1,0,0,0))
            info.compress_type=ZIP_DEFLATED
            z.writestr(info,(stage/name).read_bytes())
    payload=mem.getvalue()
    bundle=stage/"p032-public-sources.zip"
    immutable(bundle,payload)
    reference=dict(file=bundle.name,bytes=len(payload),sha256=sha(payload))
    if mirror:
        if subprocess.run(["gcloud","storage","objects","describe",GCS],capture_output=True).returncode:
            command("cp","--if-generation-match=0",str(bundle),GCS)
        generation=command("objects","describe",GCS,"--format=value(generation)").decode().strip()
        assert generation.isdigit()
        url=GCS+"#"+generation
        restored=command("cat",url)
        assert restored==payload
        with ZipFile(io.BytesIO(restored)) as z:
            assert sorted(z.namelist())==sorted(members)
            for name,m in members.items():
                entry=z.read(name)
                assert len(entry)==m["bytes"] and sha(entry)==m["sha256"]
        reference.update(uri=GCS,generation=generation,complete_generation_readback=True,member_readbacks=len(members),
                         restore="gcloud storage cp '"+url+"' p032-public-sources.zip")
    return dict(status="PASS",reference=reference,members=members,source_archives=archives,
                authors_code_search=scripts,
                separate_search_inventory="See ../msstats/P032-SOURCES.json for 12 RAW files, 12 pepXML files, FASTA and 2 SDRFs.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--mirror",action="store_true",help="Mirror these four unmodified public reference inputs at the authorized GCS prefix.")
    a=cli.parse_args()
    result=collect(a.stage,a.mirror)
    with a.out.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
