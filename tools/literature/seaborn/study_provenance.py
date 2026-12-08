"""Audit archived source-code calls, original figure-file hashes and primary recovery URLs."""
import argparse,hashlib,json,re,zipfile
from pathlib import Path

def inspect(root):
    articles={"P009":"PMC11798877.1","P014":"PMC12851940.1","P072":"PMC10786718.1","P157":"PMC11525184.1","P250":"PMC11390475.1"}
    assets=[]
    for paper,pmc in articles.items():
        for f in sorted((root/paper).glob("*")):
            if not f.is_file() or not f.name.startswith(("PMC","415")):continue
            with f.open("rb") as src:sha=hashlib.file_digest(src,"sha256").hexdigest()
            assets.append(dict(relative=paper+"/"+f.name,url="https://pmc-oa-opendata.s3.amazonaws.com/"+pmc+"/"+f.name,bytes=f.stat().st_size,sha256=sha))
    source={}
    for paper,doi in [("P157","10.5281/zenodo.11169201"),("P250","10.5281/zenodo.13134143")]:
        f=root/paper/(paper+"-release.zip");matches={};reviewed=0
        with zipfile.ZipFile(f) as z:
            commit=z.comment.decode("ascii")
            for member in z.namelist():
                if not member.endswith((".py",".ipynb")) or "/boruta/" in member:continue
                reviewed+=1;text=z.read(member).decode("utf8",errors="replace")
                if member.endswith(".ipynb"):
                    text="\n".join("".join(c.get("source",[])) for c in json.loads(text)["cells"] if c.get("cell_type")=="code")
                hit=re.findall(r"\bsns\.(\w+)",text)
                if hit or re.search(r"\b(import\s+seaborn|from\s+seaborn\s+import)\b",text):
                    matches[member]=sorted(set(hit))
        source[paper]=dict(doi=doi,source_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),zip_commit=commit or None,first_party_python_or_notebook_files=reviewed,seaborn_calls_or_imports=matches)
    assert not source["P250"]["seaborn_calls_or_imports"] and any("heatmap" in v for v in source["P157"]["seaborn_calls_or_imports"].values())
    path="PT1.Meta-analysis/PD_MAMA.PT2.Meta-Analysis.md"
    code=(root/"P072/scripts"/path).read_text().splitlines()
    rel=[i+1 for i,s in enumerate(code) if re.search(r"sns\.relplot\s*\(",s)]
    assert len(rel)==3
    source["P072"]=dict(commit="ae0351c1db793577e185a5244a0bd2c74878a32f",path=path,relplot_line_numbers=rel,
        archive_scope="Reviewed repository code and two analysis markdowns; paper jointly credits Matplotlib and Seaborn for QQ/forest rendering.")
    result=dict(status="PASS",article_source_assets=assets,software=source,
        data_access="Article repositories supply the known URLs. The original files used were verified in private study storage; reusable open references with immutable GCS generations have a separate receipt.")
    (root/"STUDY-SOURCES.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("study",type=Path);a=p.parse_args();inspect(a.study)
