"""Verify the 18 Zenodo GWAS entries and restore the four Figure 6 disease pairs plus stroke."""
import argparse,concurrent.futures,hashlib,json,os,time,urllib.request,zlib
from pathlib import Path

RECORD=12796497
DOI="10.5281/zenodo.12796497"
DISEASES=["Bowel_cancer","Breast_cancer","Chronic_bronchitis-emphysema","Diabetes","Heart_disease",
          "High_blood_pressure","Prostate_cancer","Severe_depression","Stroke"]
SELECTED=["Heart_disease","Stroke","Breast_cancer","Prostate_cancer","Diabetes"]
EXPECTED="CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N TEST BETA SE CHISQ LOG10P EXTRA".split()


def request(url,extra=None):
    headers={"User-Agent":"OmicsMatic-public-GWAS-audit/1.0","Accept-Encoding":"identity"}
    return urllib.request.urlopen(urllib.request.Request(url,headers={**headers,**(extra or {})}),timeout=180)


def digest(path,alg):
    with path.open("rb") as f:return hashlib.file_digest(f,alg).hexdigest()


def header(row):
    with request(row["url"]+"?mode=header",{"Range":"bytes=0-65535"}) as f:
        b=f.read(65536);status=f.status;span=f.headers.get("Content-Range")
    if status==206:assert span=="bytes 0-65535/"+str(row["bytes"])
    layers=0
    while b.startswith(b"\x1f\x8b"):
        b=zlib.decompressobj(31).decompress(b,1<<20);layers+=1
    cols=b.splitlines()[0].decode().split()
    assert cols==EXPECTED and layers in (1,2),(row["file"],cols)
    return dict(gzip_layers=layers,header=cols,range_status=status,content_range=span)


def acquire(root,row):
    path=root/row["file"];part=path.with_name(path.name+".part")
    def valid(p):
        return p.is_file() and p.stat().st_size==row["bytes"] and digest(p,"md5")==row["zenodo_md5"]
    if not valid(path):
        for attempt in range(4):
            try:
                if valid(part):os.replace(part,path);break
                offset=part.stat().st_size if part.exists() else 0
                if offset>=row["bytes"]:part.unlink();offset=0
                url=row["url"]+"?download=1&source=omicsmatic"
                with request(url,{"Range":f"bytes={offset}-"} if offset else {}) as src:
                    append=offset>0 and src.status==206
                    if append:assert src.headers.get("Content-Range","").startswith(f"bytes {offset}-")
                    with part.open("ab" if append else "wb") as dst:
                        while buf:=src.read(1<<20):dst.write(buf)
                if not valid(part):raise ValueError("Incomplete source response")
                os.replace(part,path);break
            except (OSError,ValueError):
                if attempt==3:raise
                time.sleep(2**attempt)
    assert valid(path)
    row["sha256"]=digest(path,"sha256")
    print("verified",row["file"],flush=True)


def main(root,out):
    url=f"https://zenodo.org/api/records/{RECORD}"
    with request(url) as f:m=json.load(f)
    assert m["doi"]==DOI and m["metadata"]["license"]["id"]=="cc-by-4.0"
    files=sorted((dict(file=x["key"],bytes=x["size"],zenodo_md5=x["checksum"].removeprefix("md5:"),url=x["links"]["self"])
                  for x in m["files"]),key=lambda x:x["file"])
    assert [r["file"] for r in files]==sorted(d+"_"+m+".txt.gz" for d in DISEASES for m in ("PHECODE","LTPI"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        for r,h in zip(files,pool.map(header,files)):r.update(h)
    selected=[r for r in files if any(r["file"].startswith(d+"_") for d in SELECTED)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda r:acquire(root,r),selected))
    report=dict(status="PASS",source=url,doi=DOI,zenodo_revision=m["revision"],license="CC BY 4.0",files=files,
                checked_all_headers=len(files),full_source_archives=len(selected),full_download_diseases=SELECTED,
                scope="Metadata and gzip headers for nine pairs; full compressed source digests for the five selected pairs.")
    with out.open("x") as f:json.dump(report,f,indent=2);f.write("\n")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage",type=Path,required=True);cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args();main(a.stage,a.out)
