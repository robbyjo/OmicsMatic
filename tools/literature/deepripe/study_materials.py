"""Pin the unmodified public paper material, author release members and human reference responses."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
from urllib.request import Request, urlopen
import zipfile

PMC="https://pmc-oa-opendata.s3.amazonaws.com/"
DIRECT={
 "P238-s3.xlsx":PMC+"PMC11339621.1/mmc4.xlsx","P238-s2.xlsx":PMC+"PMC11339621.1/mmc3.xlsx",
 "P238-supp.pdf":PMC+"PMC11339621.1/mmc1.pdf",
 "P154-supp.pdf":PMC+"PMC11525182.1/41588_2024_1919_MOESM1_ESM.pdf",
 "P154-supp.xlsx":PMC+"PMC11525182.1/41588_2024_1919_MOESM4_ESM.xlsx",
 "P238-README.md":"https://raw.githubusercontent.com/gxiaolab/SpliTWAS/adad2eaf647af97056e3043dce43ae2d82cfe956/README.md",
}
ARCHIVES={
 "12742874":("deeprvat.zip","844b87ecb26eb7061180fbbb86ee9e25",{
    "P154-variants.parquet":"example/variants.parquet","P154-annotations.parquet":"example/annotations.parquet",
    "P154-quickstart.md":"docs/quickstart.md","P154-LICENSE":"LICENSE","P154-annotations.py":"deeprvat/annotations/annotations.py",
    "P154-deepripe.snakefile":"pipelines/annotations/deepripe.snakefile"}),
 "12742896":("deeprvat-analysis.zip","897cad0dee552b63aa88f517fcbd91cb",
    {"P154-"+dest:"deeprvat-analysis-main/feature_importance/shap/"+name for dest,name in
     [("shap-utils.py","utils.py"),("shap_score_per_sampling.pkl","shap_score_per_sampling.pkl"),
      ("shap_relative_per_sampling.pkl","shap_relative_per_sampling.pkl"),("README.md","README.md"),
      ("explainer.ipynb","explainer.ipynb")]}),
}


def source_file(url,path):
    if not path.is_file():
        part=path.with_suffix(path.suffix+".part")
        with urlopen(Request(url,headers={"User-Agent":"OmicsMatic-study-validation"}),timeout=180) as incoming, part.open("wb") as out:
            shutil.copyfileobj(incoming,out)
        part.replace(path)


def identity(path,url,**details):
    with path.open("rb") as stream:
        digest=hashlib.file_digest(stream,"sha256").hexdigest()
    return dict(name=path.name,source_url=url,bytes=path.stat().st_size,sha256=digest,**details)


def sources(refs,archives,windows):
    rows=[]
    refs.mkdir(parents=True,exist_ok=True)
    archives.mkdir(parents=True,exist_ok=True)
    for name,url in DIRECT.items():
        path=refs/name;source_file(url,path);rows.append(identity(path,url))
    for release,(file,expected,members) in ARCHIVES.items():
        source=archives/file;url=f"https://zenodo.org/api/records/{release}/files/{file}/content"
        source_file(url,source)
        with source.open("rb") as inp:
            assert hashlib.file_digest(inp,"md5").hexdigest()==expected
        with zipfile.ZipFile(source) as doc:
            for name,member in members.items():
                raw=doc.read(member);path=refs/name
                if not path.exists():
                    path.write_bytes(raw)
                assert path.read_bytes()==raw
                rows.append(identity(path,url,archive_member=member,original_archive_md5=expected))
    for row in json.loads(windows.read_bytes()):
        original=identity(refs/row["name"],row["source_url"])
        assert original==row
        rows.append(row)
    return rows


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ["refs","archives","window-sources","out"]:
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--mirror",action="store_true")
    args=ap.parse_args()
    rows=sources(args.refs,args.archives,args.window_sources)
    if args.mirror:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"washu"))
        from study_lock import mirror
        rows=mirror(args.refs,rows,"fhs-data","joehanes/omicsmatic/references/deepripe/human-studies-v1/")
        assert all(r["full_generation_readback_verified"] for r in rows)
    result=dict(objects=len(rows),bytes=sum(x["bytes"] for x in rows),references=rows,
                P154_split_input="Restore P154-shap-utils.py, P154-shap_score_per_sampling.pkl and P154-shap_relative_per_sampling.pkl. Run study_p154.py --refs REFS --out NEW. Its P154-splits.tsv contains the source's 510 ordered split/feature values and reads archive tokens without executing serialized objects.",
                scope="Unmodified, public publisher files, software archive members and public human reference-genome responses. All newly computed study results stay outside the reference prefix.")
    args.out.write_text(json.dumps(result,indent=2)+"\n")
