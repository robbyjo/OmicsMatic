"""Install the original VEST4/OpenCRAVAT academic runtime without publishing its score database."""
import concurrent.futures as cf
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request
import zipfile

base="https://opencravat-store-aws.s3.amazonaws.com/modules/"
work,root=map(lambda s:Path(s).resolve(),sys.argv[1:3])
root.mkdir(mode=0o700,parents=True,exist_ok=True)
cache=work/"downloads";cache.mkdir(mode=0o700,exist_ok=True,parents=True)
# Annotation plugin, hg38 GENCODE mapper, reference sequence, and ordinary VCF/OpenCRAVAT input readers.
components=[("vest","annotators","4.5.2","4.0.0"),("hg38","mappers","1.47.1","1.47.1"),
            ("hg38wgs","wgs","1.0.0","1.0.0"),("cravat-converter","converters","1.1.2",None),
            ("vcf-converter","converters","2.2.1",None),("hg19","annotators","1.0.6","1.0.4"),
            ("wgvest","webviewerwidgets","1.3.0",None),("tagsampler","postaggregators","1.1.6",None),
            ("casecontrol","postaggregators","1.2.0",None),("varmeta","postaggregators","1.0.0",None),
            ("vcfinfo","postaggregators","3.2.0",None)]
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def install_comp(component):
    mod,kind,version,dv=component
    target=root/"modules"/kind/mod
    target.mkdir(parents=True,exist_ok=True,mode=0o700)
    records=[]
    for typ,v in [("code",version),("data",dv)]:
        if not v:continue
        url=base+mod+"/"+v+"/"+mod+"."+typ+".zip"
        dst=cache/(mod+"-"+v+"-"+typ+".zip")
        if not dst.is_file():
            part=cache/(dst.name+".part")
            subprocess.run(["curl","-fLsS","--retry","3","--output",str(part),url],check=True)
            assert part.stat().st_size>100
            part.rename(dst)
        with zipfile.ZipFile(dst) as z:
            files=[]
            for meta in z.infolist():
                p=target/meta.filename
                if not p.resolve().is_relative_to(target):raise ValueError(meta.filename)
                if meta.is_dir():p.mkdir(parents=True,exist_ok=True);continue
                if (meta.external_attr>>16)&0o170000==0o120000:raise ValueError("unexpected symbolic link in distribution")
                p.parent.mkdir(parents=True,exist_ok=True)
                if not p.exists() or p.stat().st_size!=meta.file_size:
                    with z.open(meta) as src,p.open("wb") as out:shutil.copyfileobj(src,out,4*1024**2)
                files.append(dict(name=meta.filename,bytes=meta.file_size,sha256=sha(p)))
        records.append(dict(type=typ,url=url,archive_sha256=sha(dst),archive_bytes=dst.stat().st_size,members=files))
    return dict(module=mod,type=kind,version=version,data_version=dv,archives=records)
def install_python():
    if not (root/"bin/python").exists():subprocess.run(["python3","-m","venv","--without-pip",str(root)],check=True)
    cmd=[sys.executable,"-m","pip","--python",str(root/"bin/python"),"--disable-pip-version-check","install","--no-cache-dir","open-cravat==3.2.4","scipy==1.15.3"]
    subprocess.run(cmd,check=True)
    return subprocess.check_output([sys.executable,"-m","pip","--python",str(root/"bin/python"),"freeze"],text=True).splitlines()
with cf.ThreadPoolExecutor(6) as pool:
    p=pool.submit(install_python)
    tasks=[pool.submit(install_comp,x) for x in components]
    entries=[f.result() for f in tasks]
    packages=p.result()
report=dict(status="PASS",framework="OpenCRAVAT 3.2.4",vest_module="4.5.2",vest_data_release="4.0.0",
            modules=entries,packages=packages,private_prefix="$HOME/.local/opt/omicsmatic/vest4/4.5.2",
            framework_license="MIT",scope="VEST reference data and installed module are held only in the private academic runtime. Consult the Karchin Lab and Johns Hopkins Technology Ventures for commercial use.")
(work/"ORIGINAL-RUNTIME.json").write_text(json.dumps(report,indent=2)+"\n")
