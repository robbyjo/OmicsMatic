"""Take reproducible complete FASTQ records from a paired ENCODE human WGBS experiment."""
import concurrent.futures, gzip, hashlib, io, json, shutil, sys, urllib.request
from pathlib import Path
from original_install import sha,fetch
EXPERIMENT="ENCSR890UQO"
FILES=("ENCFF585BXF","ENCFF851HAT")
N=25000
CHR21="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz"

def main(work):
    human=work/"human";human.mkdir(exist_ok=True)
    metadata=human/"experiment.json"
    if not metadata.exists():fetch(f"https://www.encodeproject.org/experiments/{EXPERIMENT}/?format=json",metadata)
    exp=json.loads(metadata.read_bytes()); records={v["accession"]:v for v in exp["files"]}
    assert exp["biosample_ontology"]["term_name"]=="GM12878" and exp["assay_title"]=="WGBS"
    def read_mate(pair):
        file=records[FILES[pair-1]]
        assert file["paired_end"]==str(pair) and file["paired_with"]==f"/files/{FILES[2-pair]}/"
        url=file["cloud_metadata"]["url"]
        req=urllib.request.Request(url,headers={"Range":"bytes=0-4194303","User-Agent":"OmicsMatic open WGBS comparison"})
        out=human/f"gm12878_R{pair}.fastq.gz";ids=[]
        with urllib.request.urlopen(req,timeout=45) as response,gzip.GzipFile(fileobj=response) as r,out.open("wb") as outbin,gzip.GzipFile(filename="",mode="wb",fileobj=outbin,mtime=0) as w:
            for i in range(N):
                h,seq,sep,qual=(r.readline() for _ in range(4))
                assert h.startswith(b"@") and sep.startswith(b"+") and len(seq.strip())==len(qual.strip())==file["read_length"]
                ids.append(h.split()[0].removesuffix(b"/1").removesuffix(b"/2"))
                w.writelines((h,seq,sep,qual))
            upstream_etag=response.headers.get("ETag","").strip('"')
        return ids,dict(accession=file["accession"],original_url=url,upstream_md5=file["md5sum"],upstream_file_size=file["file_size"],etag=upstream_etag,name=out.name,reads=N,read_length=file["read_length"],sha256=sha(out),bytes=out.stat().st_size)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        f1=pool.submit(read_mate,1);f2=pool.submit(read_mate,2);f3=pool.submit(fetch,CHR21,human/"chr21.fa.gz")
        ids1,r1=f1.result();ids2,r2=f2.result();f3.result()
    assert ids1==ids2 and len(set(ids1))==N
    with gzip.open(human/"chr21.fa.gz","rb") as inp, (human/"chr21.fa").open("wb") as dest:
        shutil.copyfileobj(inp,dest)
    with (human/"chr21.fa").open() as f:
        assert f.readline().strip()==">chr21"
        length=sum(len(r.strip()) for r in f)
    assert length==46709983
    result={"status":"PASS","experiment":EXPERIMENT,"biosample":"GM12878","organism":"Homo sapiens","assay":"whole-genome shotgun bisulfite sequencing","biological_replicate":2,"selection":"First 25,000 complete read pairs in deposited order; no reference mapping used in selection.","pairs":N,"read_sources":[r1,r2],"reference":{"sequence":"GRCh38 chr21","upstream":CHR21,"base_pairs":length,"gzip_sha256":sha(human/"chr21.fa.gz"),"fasta_sha256":sha(human/"chr21.fa")}}
    (work/"ORIGINAL-HUMAN.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
