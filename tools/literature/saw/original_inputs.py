"""Restore the vendor's public healthy-mouse kidney files and a deterministic paired FASTQ prefix."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import urllib.request


BASE = "https://demo.stomicsdb.tech/C02533C1_Mouse_Kidney_Stereo-seq_FF_V1.2_HE/"
FILES = {
    "outs/C02533C1.rpi":"3097ef991609f8f64c54991ee0f467fa",
    "outs/C02533C1.gef":"eba5c943b534abc815374b40a7ec55e0",
    "outs/C02533C1.tissue.gem.gz":"3d32e56edeaab1b3984479315c26adc5",
    "outs/C02533C1.tissue.gef":"d86ce302cdc72e7f0b540f3a21a3df8c",
    "outs/C02533C1.cellbin.gef":"e7a223662d0be1a3e6bcd0bde9cc129f",
    "outs/C02533C1.adjusted.cellbin.gef":"c66cdb65e8bb2bf76d4312b77e37c2a0",
    "mask/C02533C1.barcodeToPos.h5":"52f7fdbb235a279bdfc65565b1b68c12",
    "image/C02533C1_SC_20231031_203806_3.0.0.ipr":"7c3f9518ab0f9f194cb242a0341d8b84",
    "image/C02533C1_SC_20231031_203806_3.0.0.tar.gz":"c3a5321c5936afd2e4efdf37774ff1bc",
}
READS = [("reads/V350195543_L01_read_1.fq.gz","75a7a6c131593d2d67f64f447c257c59"),
         ("reads/V350195543_L01_read_2.fq.gz","f11fa68a675ccff535fc20635480f0e7")]


def get(key):
    request = urllib.request.Request(BASE+key,headers={"User-Agent":"curl/8.5.0"})
    return urllib.request.urlopen(request,timeout=180)


def hashes(path):
    md5,sha=hashlib.md5(),hashlib.sha256()
    with path.open("rb") as stream:
        while data:=stream.read(4<<20):
            md5.update(data)
            sha.update(data)
    return {"bytes":path.stat().st_size,"md5":md5.hexdigest(),"sha256":sha.hexdigest()}


def complete(key, root):
    path=root/Path(key).name
    if not path.is_file():
        temp=path.with_name(path.name+".part")
        with get(key) as stream,temp.open("wb") as out:
            while chunk:=stream.read(4<<20):
                out.write(chunk)
        if hashes(temp)["md5"]!=FILES[key]:
            raise ValueError("Downloaded input differs from publisher MD5: "+key)
        temp.rename(path)
    meta=hashes(path)
    if meta["md5"]!=FILES[key]:
        raise ValueError("Existing input differs from publisher MD5: "+key)
    return {"url":BASE+key,**meta}


def pair_prefix(count, root):
    from contextlib import ExitStack
    result=[]
    with ExitStack() as stack:
        src=[stack.enter_context(gzip.GzipFile(fileobj=stack.enter_context(get(n)))) for n,_ in READS]
        dst=[root/f"V350195543_L01.first-{count}.R{n}.fq.gz" for n in (1,2)]
        streams=[stack.enter_context(gzip.GzipFile(filename="",fileobj=stack.enter_context(p.open("xb")),
                                                   mode="wb",mtime=0)) for p in dst]
        for _ in range(count):
            a,b=([s.readline() for _ in range(4)] for s in src)
            def read_id(row):
                if not row[0].startswith(b"@") or not row[2].startswith(b"+") or not row[1].strip() or len(row[1].strip())!=len(row[3].strip()):
                    raise ValueError("Invalid FASTQ record")
                return row[0].split()[0].removesuffix(b"/1").removesuffix(b"/2")
            if read_id(a)!=read_id(b):raise ValueError("Mates disagree in source order")
            for s,row in zip(streams,(a,b)):s.writelines(row)
    for p,(key,full_md5) in zip(dst,READS):
        result.append({"url":BASE+key,"source_complete_md5_publisher":full_md5,"subset":p.name,
                       "method":"first consecutive complete FASTQ records, mate identifiers checked",
                       "records":count,**hashes(p)})
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--paired-prefix",type=int)
    parser.add_argument("--files",nargs="*",choices=list(FILES),default=[])
    args=parser.parse_args()
    args.root.mkdir(parents=True,exist_ok=True)
    if args.paired_prefix is not None and args.paired_prefix<1:parser.error("--paired-prefix must be positive")
    with ThreadPoolExecutor(3) as pool:
        results=list(pool.map(lambda k:complete(k,args.root),args.files))
    subset=pair_prefix(args.paired_prefix,args.root) if args.paired_prefix else []
    with args.out.open("x") as fh:
        json.dump({"status":"PASS","dataset":"C02533C1","publisher":"https://en.stomics.tech/col1341/index",
                   "complete_files":results,"prefixes":subset},fh,indent=2)
        fh.write("\n")
