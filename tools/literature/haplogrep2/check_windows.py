"""Exercise all pinned HSD runtimes via the packaged Java CLI on a Windows workstation."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def run(jar, refs, java, work):
    jar,refs,work=[x.resolve() for x in (jar,refs,work)]
    control=refs/"h100.hsd.txt"
    checks={}
    work.mkdir()
    for version in ("2.1.16","2.1.25","2.4.0"):
        runtime=refs/(version+".jar")
        base=[java,"-jar",str(runtime)]+(["classify"] if version=="2.4.0" else [])
        original=work/(version+"-original.tsv")
        with (work/(version+"-upstream.log")).open("wb") as log:
            subprocess.run(base+["--in",str(control),"--format","hsd","--phylotree","17","--out",str(original)],
                           capture_output=False,stdout=log,stderr=subprocess.STDOUT,cwd=work,check=True)
        dest=work/("package-"+version)
        cmd=[java,"-jar",str(jar),"haplogrep","classify-original","--input",str(control),"--format","hsd",
             "--release",version,"--phylotree","17","--haplogrep-jar",str(runtime),"--out",str(dest)]
        with (work/(version+"-package.log")).open("wb") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,cwd=work,check=True)
        product=dest/"classifications.tsv"
        if product.read_bytes()!=original.read_bytes():
            raise ValueError("Packaged Windows classification differs: "+version)
        with product.open(encoding="utf8",newline="") as f: rows=list(csv.DictReader(f,delimiter="\t"))
        if len(rows)!=1 or rows[0]["Haplogroup"]!="H100":raise ValueError("Wrong original test assignment")
        checks[version]=dict(runtime_sha256=sha(runtime),report_sha256=sha(product),columns=list(rows[0]),
                             haplogroup=rows[0]["Haplogroup"],direct_and_packaged_byte_identical=True)
    return dict(status="PASS",jar_sha256=sha(jar),public_input_sha256=sha(control),releases=checks)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","refs","work","out"):p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--java",default="java")
    a=p.parse_args()
    a.out.write_bytes((json.dumps(run(a.jar,a.refs,a.java,a.work),indent=2)+"\n").encode())
