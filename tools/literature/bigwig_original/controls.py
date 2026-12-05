"""Build small section-aware control tracks with UCSC and run its original converters."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import urllib.request

HEART = "references/ENCFF648CMZ.bigWig"
HEART_URL = "https://encode-public.s3.amazonaws.com/2017/01/31/b705b064-f42f-42ad-85fb-bf9bc2250784/ENCFF648CMZ.bigWig"
PROGRAMS = {
    "v479/bigWigToWig":"10e7002c1aa9ffdbce6872abac75f87655476b6aeffa6d3eca89e70e6f2d29d7",
    "v479/bedGraphToBigWig":"22baf42aa4f01fa66a74a4d77afc6bbf5bc8354978aa2b7251a18ef9a1cc3c89",
    "v479/wigToBigWig":"0c047b42c567a7f117ca33677cc56b585a323f2e7e7d828ad0b2b6c5aec66308",
    "v479/bigWigInfo":"fe0ae7717bae2a5e27feca67a3146e427013c1bdee654f4150b8dad9197e360c",
    "current/bigWigToWig":"fe8db32ac5893ceec571448784531717503a266179451482f7a2072909f31c7a",
}


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fetch(work, name, url, expected, executable=False):
    p = work / name
    if not p.exists():
        p.parent.mkdir(parents=True,exist_ok=True)
        with urllib.request.urlopen(url) as stream:
            data = stream.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError(f"The upstream {name} payload changed; select the recorded version before comparing.")
        with p.open("xb") as out:
            out.write(data)
    if not p.is_file() or sha(p) != expected:
        raise ValueError(f"Unexpected control or executable: {p}")
    if executable:
        p.chmod(0o700)
    return {"url":url,"sha256":expected,"bytes":p.stat().st_size}


def fixtures(work):
    d = work / "formats"
    d.mkdir()
    (d/"chrom.sizes").write_text("chr1\t200\nchr2\t80\n")
    sources = {
        "bedGraph": ("bedGraphToBigWig","chr1\t0\t5\t1.2345678\nchr1\t8\t12\t-0.0\nchr1\t17\t63\t0.000012345\nchr1\t70\t76\t9876543.25\nchr2\t6\t10\t-2.75\n"),
        "variableStep": ("wigToBigWig","variableStep chrom=chr1 span=4\n1 1.2345678\n9 -0.0\n18 0.000012345\n71 9876543.25\nvariableStep chrom=chr2 span=2\n7 -2.75\n"),
        "fixedStep": ("wigToBigWig","fixedStep chrom=chr1 start=1 step=8 span=4\n1.2345678\n-0.0\n0.000012345\n9876543.25\nfixedStep chrom=chr2 start=7 step=4 span=2\n-2.75\n")}
    for name,(writer,values) in sources.items():
        source=d/(name+".txt")
        source.write_text(values)
        for encoding,options in (("z",[]),("plain",["-unc"])):
            dest=d/f"{name}-{encoding}.bw"
            subprocess.run([work/"v479"/writer,"-itemsPerSlot=2","-blockSize=2",*options,
                            source,d/"chrom.sizes",dest],check=True)
    (d/"named.bed").write_text("chr2\t6\t8\tsecond\nchr1\t8\t11\tfirst\nchr1\t9\t12\tduplicate\n")
    (d/"positions.txt").write_text("chr2:7-8\nchr1:9-11\nchr1:10-12\n")
    (d/"heart.bed").write_text("chr1\t629464\t629470\tatrial_A\nchr1\t629467\t629473\tatrial_B\n")


def cases():
    for fmt in ("bedGraph","variableStep","fixedStep"):
        for compression in ("z","plain"):
            prefix=f"{fmt}-{compression}"
            source="formats/"+prefix+".bw"
            for label,opts in (("whole",[]),("overlap",["-chrom=chr1","-start=9","-end=11"]),
                               ("gap",["-chrom=chr1","-start=13","-end=16"])):
                yield f"{prefix}-{label}",source,opts,True
        source=f"formats/{fmt}-z.bw"
        for label,opts in (("bed4",["-bed=formats/named.bed"]),
                           ("positions",["-positions=formats/positions.txt"]),
                           ("ranges",["-range=chr2:7-8","-range=chr1 8 11","-range=chr1:10-12"]),
                           ("skipped-unknown",["-chrom=chrAbsent","-skipChromCheck"])):
            yield f"{fmt}-{label}",source,opts,False
    for label,opts,both in (("whole",[],True),("chr1",["-chrom=chr1"],True),
                            ("interval",["-chrom=chr1","-start=629464","-end=629480"],True),
                            ("named-overlaps",["-bed=formats/heart.bed"],False)):
        yield "heart-"+label,HEART,opts,both


def original(work):
    programs = {}
    for name,digest in PROGRAMS.items():
        key,exe=name.split("/")
        directory="linux.x86_64.v479" if key=="v479" else "linux.x86_64"
        url=f"https://hgdownload.soe.ucsc.edu/admin/exe/{directory}/{exe}"
        programs[name]=fetch(work,name,url,digest,True)
    heart=fetch(work,HEART,HEART_URL,"8940e6200953010dd5fda4d96af8ec3dbf9e931afdbf4c21954f6d7bab60e464")
    fixtures(work)
    dest=work/"original"
    dest.mkdir()
    records={}
    for label,track,opts,both in cases():
        result={}
        for version in (("v479","current") if both else ("current",)):
            target=dest/(label+"-"+version+".wig")
            cmd=[str(work/version/"bigWigToWig"),*opts,track,str(target)]
            subprocess.run(cmd,cwd=work,env=dict(os.environ,LC_ALL="C"),check=True)
            data=target.read_bytes()
            result[version]={"sha256":hashlib.sha256(data).hexdigest(),"lines":data.count(b"\n"),"bytes":len(data)}
        if both and result["v479"]!=result["current"]:
            raise ValueError(f"UCSC release editions disagree for {label}")
        records[label]={"input":track,"input_sha256":sha(work/track),"options":opts,"original":result}
    return {"programs":programs,"human_reference":heart,
            "source":{"479":"864846249d1323e9d51366ea37d6b3684b0abc9b",
                      "506_branch.2":"00daf048d97cc8f1b41731fb726f209e3a9a1588"},"cases":records}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    receipt=original(a.work.resolve())
    (a.work/"ORIGINAL-CONTROLS.json").write_text(json.dumps(receipt,indent=2)+"\n")
