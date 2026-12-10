"""Restore P046's public processed assay, source metadata and aggregate class-distance table."""
import argparse,csv,hashlib,io,json,subprocess,tarfile
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZIP_DEFLATED,ZipFile,ZipInfo
from study_inputs import rows

TOP="https://data.nemoarchive.org/publication_release/Weill_Neurohub_Shen_3D_Epigenome_Human_Cortex-bag-2026-06-02.tgz"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/"
GH="https://raw.githubusercontent.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/353b9a93ec420b20c7cf2e2f3949e36759a3af04/Fig3/scRNA-seq/"
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/scdist/p046-cortex-v1/"
MEX="LHX2.mex.tar.gz"

def hashfile(path,alg="sha256"):
    with path.open("rb") as f:return hashlib.file_digest(f,alg).hexdigest()

def acquire(p,url):
    if not p.exists():
        part=p.with_suffix(p.suffix+".partial")
        with urlopen(url,timeout=180) as inp,part.open("xb") as out:
            while chunk:=inp.read(1<<20):out.write(chunk)
        part.rename(p)
    return p

def member(tail, name):
    with tarfile.open(tail) as z:
        m=next(m for m in z.getmembers() if m.name.endswith("/"+name))
        return z.extractfile(m).read().decode()

def pin(p,prefix):
    uri=prefix+p.name
    gs=["gcloud","storage"];desc=[*gs,"objects","describe",uri,"--format=value(generation)"]
    check=subprocess.run(desc,capture_output=True)
    if check.returncode:
        subprocess.run([*gs,"cp","--if-generation-match=0",str(p),uri],check=True,capture_output=True)
        check=subprocess.run(desc,capture_output=True,check=True)
    generation=check.stdout.decode().strip();assert generation.isdigit()
    h=hashlib.sha256();size=0
    with subprocess.Popen([*gs,"cat",uri+"#"+generation],stdout=subprocess.PIPE) as proc:
        while chunk:=proc.stdout.read(1<<20):h.update(chunk);size+=len(chunk)
        assert proc.wait()==0
    assert size==p.stat().st_size and h.hexdigest()==hashfile(p)
    return dict(uri=uri,generation=generation,bytes=size,sha256=h.hexdigest(),complete_generation_readback=True,
                restore="gcloud storage cp '"+uri+"#"+generation+"' '"+p.name+"'")

def collect(root):
    top=acquire(root/"public-locator-bag.tgz",TOP)
    childline=next(l for l in member(top,"fetch.txt").splitlines() if "Analysis_bag_5_" in l and "10x" in l)
    childurl,n,childkey=childline.split("\t");assert int(n)>0
    sub=acquire(root/"analysis-10x.tgz",childurl)
    sums=dict(line.split(None,1)[::-1] for line in member(top,"manifest-sha256.txt").splitlines())
    assert hashfile(sub)==sums[childkey] and sub.stat().st_size==int(n)
    expected=dict(line.split(None,1)[::-1] for line in member(sub,"manifest-md5.txt").splitlines())
    records={}
    for line in member(sub,"fetch.txt").splitlines():
        url,n,local=line.split("\t");name=Path(local).name
        assert url.startswith("https://data.nemoarchive.org/") and "/processed/counts/" in url
        p=acquire(root/name,url)
        assert p.stat().st_size==int(n) and hashfile(p,"md5")==expected[local]
        records[name]=dict(source=url,bytes=int(n),md5=expected[local],sha256=hashfile(p))
    assert records[MEX]["sha256"]=="eb9e9ca760269983522477b4bfc3607f3b92322b2e3e2227449564d7cce3d590"
    url=PMC+"41586_2026_10987_MOESM4_ESM.zip";archive=acquire(root/"supplement.zip",url)
    with ZipFile(archive) as z:
        workbook=z.read("2025-05-12504B-s4/Table7.xlsx")
    assert hashlib.sha256(workbook).hexdigest()=="62920ea48214d61c5a4ab3b5da898b14bda2f69b2b68c71507f259cc15f89def"
    wb=root/"Table7.xlsx"
    if wb.exists():assert wb.read_bytes()==workbook
    else:wb.write_bytes(workbook)
    result=list(rows(wb,4));assert len(result)==16
    tmp=io.StringIO();writer=csv.DictWriter(tmp,fieldnames=list(result[0]),delimiter="\t",lineterminator="\n")
    writer.writeheader();writer.writerows(result)
    content={"tab4-public-distances.tsv":tmp.getvalue().encode(),"public-locator-bag.tgz":top.read_bytes(),"analysis-10x.tgz":sub.read_bytes()}
    for name in records:
        if name!=MEX:content[name]=(root/name).read_bytes()
    bundle=root/"p046-public-source-metadata.zip"
    buf=io.BytesIO()
    with ZipFile(buf,"w") as z:
        for name,data in sorted(content.items()):
            info=ZipInfo(name,(1980,1,1,0,0,0));info.compress_type=ZIP_DEFLATED;z.writestr(info,data)
    if bundle.exists():assert bundle.read_bytes()==buf.getvalue()
    else:bundle.write_bytes(buf.getvalue())
    with ZipFile(bundle) as z:assert all(z.read(name)==data for name,data in content.items())
    return dict(status="PASS",nemo_publication=TOP,analysis_locator=childurl,processed_assets=records,
                journal=dict(archive=url,archive_sha256=hashfile(archive),member="2025-05-12504B-s4/Table7.xlsx",
                             workbook_sha256=hashfile(wb),bytes=wb.stat().st_size,metadata="Tab7_3",class_results="Tab7_4",
                             restore="Extract this member from the original journal archive to recover the cell metadata."),
                pinned=[pin(root/MEX,PREFIX),pin(bundle,PREFIX)],
                members={k:{"bytes":len(v),"sha256":hashlib.sha256(v).hexdigest()} for k,v in sorted(content.items())},
                scope="Reference storage contains unmodified public processed MEX, public locator manifests and the authors' published aggregate scores. New respondent/cell-level outputs remain private.")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage",type=Path,required=True);cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args();out=collect(a.stage)
    with a.out.open("x") as f:json.dump(out,f,indent=2);f.write("\n")
