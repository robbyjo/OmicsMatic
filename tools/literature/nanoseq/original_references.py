"""Acquire only released upstream NanoSeq software, its test materials and runtime dependencies."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import tarfile
import tempfile
import urllib.request

REV="fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7"
BIOC="e4ab4a349b79e6998b16ce2728927b482ae45fe2"
CRAN="https://cran.r-project.org/src/contrib/"
UBUNTU="https://archive.ubuntu.com/ubuntu/pool/"
SOURCES={
    "NanoSeq-3.5.5.tar.gz":("https://codeload.github.com/cancerit/NanoSeq/tar.gz/"+REV,"feee12050c6a9d312d06c122f2791324cec012a9f1618fe2510ea0c0ac56ca8c"),
    "libdeflate-v1.12.tar.gz":("https://github.com/ebiggers/libdeflate/archive/v1.12.tar.gz","ba89fb167a5ab6bbdfa6ee3b1a71636e8140fa8471cce8a311697584948e4d06"),
    "htslib-1.14.tar.bz2":("https://github.com/samtools/htslib/releases/download/1.14/htslib-1.14.tar.bz2","ed221b8f52f4812f810eebe0cc56cd8355a5c9d21c62d142ac05ad0da147935f"),
    "libgzstream-dev_1.5+git20171107.9a20658-1_amd64.deb":(UBUNTU+"universe/libg/libgzstream/libgzstream-dev_1.5+git20171107.9a20658-1_amd64.deb","2cc706d31c0f68e678c5bbee09625aeb0ade42b736edd226d73e49a9a3ce5f16"),
    "libcapture-tiny-perl_0.48-2_all.deb":(UBUNTU+"main/libc/libcapture-tiny-perl/libcapture-tiny-perl_0.48-2_all.deb","69833651456786ce5aafc58566b68b09185c60c57c797b19d07e3b17ba620323"),
    "libfile-which-perl_1.27-2_all.deb":(UBUNTU+"main/libf/libfile-which-perl/libfile-which-perl_1.27-2_all.deb","b6739ffa79ccb68591baea7175297d554b47e77358368a6a8aa980335099d163"),
    "deepSNV-1.58.0.tar.gz":("https://codeload.github.com/bioc/deepSNV/tar.gz/"+BIOC,"ed8ff41fa7e2fdce2fb19a2f439159f9e8cd21741fea88222de45976220e3016"),
    "epitools_0.5-10.1.tar.gz":(CRAN+"Archive/epitools/epitools_0.5-10.1.tar.gz","b418854de1fcedd126f3bf19dc27e8a71ee6efae5371098ab64a53a2d51d164b"),
    "seqinr_4.2-44.tar.gz":(CRAN+"seqinr_4.2-44.tar.gz","09dc45c9c3c23317c4bf3f661d9f6333a90818f29b32075b28dedf310febfd19"),
    "segmented_2.3-0.tar.gz":(CRAN+"segmented_2.3-0.tar.gz","c8bef80aa4dad70a88add3f1203082cad4d53f9ffd393e5ff017378b42c4038a")
}


def obtain(root):
    root.mkdir(exist_ok=True,parents=True)
    rows=[]
    for name,(url,expected) in SOURCES.items():
        target=root/name
        if not target.exists():
            try:
                with urllib.request.urlopen(url,timeout=120) as f:data=f.read()
            except urllib.error.HTTPError as ex:
                if ex.code!=404 or not url.startswith(CRAN) or "/Archive/" in url:raise
                with urllib.request.urlopen(CRAN+"Archive/"+name.split("_")[0]+"/"+name,timeout=120) as f:data=f.read()
            if sha256(data).hexdigest()!=expected:raise ValueError("Unexpected downloaded source: "+name)
            with target.open("xb") as f:f.write(data)
        if sha256(target.read_bytes()).hexdigest()!=expected:raise ValueError("Unexpected source: "+name)
        rows.append(dict(name=name,source=url,sha256=expected,bytes=target.stat().st_size))
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mirror",action="store_true")
    args=p.parse_args();rows=obtain(args.refs)
    fixtures={}
    with tarfile.open(args.refs/rows[0]["name"]) as archive:
        for item in archive:
            _,_,name=item.name.partition("/")
            if item.isfile() and name.startswith("test/"):
                fixtures[name]=dict(bytes=item.size,sha256=sha256(archive.extractfile(item).read()).hexdigest())
    if len(fixtures)!=19:raise ValueError("Unexpected original test fixture inventory")
    receipt=dict(status="PASS",source_revision=REV,sources=rows,original_test_members=fixtures,scope="Only exact published software and unmodified public test data.")
    if args.mirror:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
        with tempfile.TemporaryDirectory(dir=args.refs) as d:
            file=Path(d)/"source-and-official-test.tar"
            with tarfile.open(file,"w",format=tarfile.USTAR_FORMAT) as tar:
                for row in rows:
                    info=tarfile.TarInfo(row["name"]);info.size=row["bytes"];info.mode=0o644
                    with (args.refs/row["name"]).open("rb") as f:tar.addfile(info,f)
            meta=dict(name=file.name,bytes=file.stat().st_size,sha256=sha256(file.read_bytes()).hexdigest())
            receipt["objects"]=[mirror_original(file,file.name,meta,"gs://fhs-data/joehanes/omicsmatic/references/nanoseq/3.5.5/")]
    with args.out.open("x") as f:json.dump(receipt,f,indent=2);f.write("\n")


if __name__=="__main__":main()
