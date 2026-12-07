"""Reproduce the released SUPPA2 tutorial using its deposited human measurements."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

SRC = {"2.3": "24a095cd339bbb708f6ea255afe4b902a6a79712", "2.4": "cda335d4a028c1af3ade440b856df61753f18a99"}
DATA = "877f885c915f521385c321760239cbaae932a0f9"
REF = {"chr11.gtf": "annotation/Homo_sapiens.GRCh37.75.formatted.gtf.gz", "chr11.ioe": "annotation/hg19_ensembl_events_all_events.ioe.gz",
       "iso_tpm_formatted.txt": "additional_files/iso_tpm_formatted.txt.gz", "Busskamp_multicondition.SE.dpsi": "additional_files/Busskamp_multicondition.SE.dpsi.gz",
       "Busskamp_multicondition.SE.psivec": "additional_files/Busskamp_multicondition.SE.psivec.gz", "published.dpsi": "additional_files/TRA2_diffSplice.dpsi.gz"}
GENES = ("SE", "SS", "MX", "RI", "FL")

def prepare(r):
    i = r/"inputs"
    i.mkdir(exist_ok=True)
    for dest, source in REF.items():
        with gzip.open(r/"refs"/Path(source).name, "rb") as src, (i/dest).open("wb") as out:
            if dest.startswith("chr11"):
                for n, line in enumerate(src):
                    if line.startswith(b"chr11\t") or (dest.endswith("ioe") and n == 0):
                        out.write(line)
            else:
                shutil.copyfileobj(src, out)
    split(i/"iso_tpm_formatted.txt", i/"TRA2_NC_iso.tpm", i/"TRA2_KD_iso.tpm")
    for file in ("dpsi","psivec"):
        with (i/("Busskamp_multicondition.SE."+file)).open() as src, (i/("Busskamp.chr11."+file)).open("w") as out:
            out.writelines(line for line in src if ";SE:chr11:" in line.split("\t",1)[0])
    return i

def split(original, nc, kd):
    with original.open() as src, nc.open("w") as n, kd.open("w") as k:
        for j, line in enumerate(src):
            a=line.rstrip("\n").split("\t")
            index=a[:1] if j else []
            n.write("\t".join(index+a[len(index):len(index)+3])+"\n")
            k.write("\t".join(index+a[len(index)+3:])+"\n")

def plans(i, psi, ver):
    return {
        "strict": ["generateEvents","-i",i/"chr11.gtf","-f","ioe","-e",*GENES,"-b","S"],
        "variable": ["generateEvents","-i",i/"chr11.gtf","-f","ioe","-e",*GENES,"-b","V","-t","10"],
        "isoforms": ["generateEvents","-i",i/"chr11.gtf","-f","ioi","-p"],
        "psi": ["psiPerEvent","-i",i/"chr11.ioe","-e",i/"iso_tpm_formatted.txt","-s"],
        "filtered": ["psiPerEvent","-i",i/"chr11.ioe","-e",i/"iso_tpm_formatted.txt","-f","5","-s"],
        "isoform-psi": ["psiPerIsoform","-g",i/"chr11.gtf","-e",i/"iso_tpm_formatted.txt"],
        "dbscan": ["clusterEvents","-d",i/"Busskamp_multicondition.SE.dpsi","-p",i/"Busskamp_multicondition.SE.psivec","-g","1-3,4-6,7-9,10-12","-e","0.2","-n","20"],
        "optics": ["clusterEvents","-d",i/"Busskamp.chr11.dpsi","-p",i/"Busskamp.chr11.psivec","-g","1-3,4-6,7-9,10-12","-e","0.2","-s","0.1","-n","5","-c","OPTICS"],
        "empirical": ["diffSplice","-m","empirical","-gc","-i",i/"chr11.ioe","-p",psi/"TRA2_KD_events.psi",psi/"TRA2_NC_events.psi","-e",i/"TRA2_KD_iso.tpm",i/"TRA2_NC_iso.tpm"],
        "classical": ["diffSplice","-m","classical","-gc","-i",i/"chr11.ioe","-p",psi/"TRA2_KD_events.psi",psi/"TRA2_NC_events.psi","-e",i/"TRA2_KD_iso.tpm",i/"TRA2_NC_iso.tpm"]}

def main():
    ap=argparse.ArgumentParser();ap.add_argument("root",type=Path);ap.add_argument("--runtime",type=Path,default=Path.home()/".local/opt/omicsmatic/suppa2");a=ap.parse_args()
    root=a.root.resolve(); i=prepare(root); runs=[]
    for ver in SRC:
        case=root/"direct"/ver;case.mkdir(parents=True,exist_ok=True);p=plans(i,case,ver)
        def run(k):
            cwd=case/k;cwd.mkdir(exist_ok=True)
            cmd=[a.runtime/ver/"bin/python","-B",a.runtime/ver/"suppa.py",*p[k],"-o",cwd/"events"]
            env=dict(os.environ,PYTHONHASHSEED="0",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
            with (cwd/"external.log").open("wb") as log:
                rc=subprocess.run(cmd,cwd=cwd,stdout=log,stderr=subprocess.STDOUT,env=env).returncode
            products={f.name:{"bytes":f.stat().st_size,"lines":sum(1 for _ in f.open("rb"))} for f in sorted(cwd.glob("events*"))}
            if (ver,k)==("2.3","classical"):
                assert rc!=0 and "nan_th" in (cwd/"external.log").read_text() and not products
                return dict(version=ver,mode=k,expected_original_exit=rc,diagnostic="calculate_delta_psi() missing nan_th",products={})
            if rc or not products: raise RuntimeError((ver,k,rc,(cwd/'external.log').read_text()[-900:]))
            return dict(version=ver,mode=k,products=products)
        with concurrent.futures.ThreadPoolExecutor(3) as e:runs.extend(e.map(run,list(p)[:-2]))
        split(case/"psi/events.psi",case/"TRA2_NC_events.psi",case/"TRA2_KD_events.psi")
        with concurrent.futures.ThreadPoolExecutor(2) as e:runs.extend(e.map(run,["empirical","classical"]))
    (root/"ORIGINAL-DIRECT.json").write_text(json.dumps({"source":SRC,"data_commit":DATA,"runs":runs},indent=2)+"\n")
if __name__=="__main__":main()
