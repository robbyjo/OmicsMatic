"""Exercise original R non-estimable fits, invalid model settings and missing prerequisites."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

def call(args,cwd,log):
    with (cwd/log).open("wb") as f:r=subprocess.run([str(s) for s in args],cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
    return r.returncode

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","source","runtime","samples","amplicons","reference","out","receipt"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    for k,v in vars(a).items():setattr(a,k,v.resolve())
    d=a.out;d.mkdir(parents=True,exist_ok=False);src=a.source/"bin/compute_background_noise_thresholds.R";exe=a.runtime/"bin/Rscript"
    counts=d/"sparse.tsv";counts.write_text("ID\tAmplicon\tChromosome\tPosition\tReference base\tDepth\tA count\tC count\tG count\tT count\nL1\tA1\t1\t21\tA\t40\t38\t1\t1\t0\n")
    base=["java","-jar",a.jar,"ampliconseq"];rbase=[exe,"--vanilla",src,"--pileup-counts",counts]
    results={}
    for tag,opts,rc in [("non_estimable",[],0),("invalid_fit",["--minimum-number-for-fitting","4"],2)]:
        direct=d/(tag+"-direct");direct.mkdir();pack=d/(tag+"-pack")
        r=call(rbase+["--position-thresholds",direct/"position-thresholds.tsv","--library-thresholds",direct/"library-thresholds.tsv",*opts],d,tag+"-direct.log")
        java=call(base+["fit-noise-original","--source",a.source,"--rscript",exe,"--pileup-counts",counts,*opts,"--out",pack],d,tag+"-pack.log")
        assert (r==0)==(rc==0) and java==rc
        results[tag]={"original_exit":r,"packaged_exit":java}
        if rc==0:
            for k in ("position","library"):
                filename=k+"-thresholds.tsv";b=(direct/filename).read_bytes()
                assert b==(pack/filename).read_bytes() and len(b.splitlines())==1
            warn=(pack/"WARNINGS.md").read_text();assert "no estimable position thresholds" in warn and "no estimable library thresholds" in warn
            results[tag].update(all_headers_equal=True,source_header_only_tables=2,visible_warning=True)
    missing=d/"missing-r"
    x=call(base+["fit-noise-original","--source",a.source,"--rscript",d/"no-Rscript","--pileup-counts",counts,"--out",missing],d,"missing-r.log")
    assert x==3
    results["missing_r"]={"packaged_exit":x}
    conf=d/"vep-settings.json";conf.write_text(json.dumps({"vepAnnotation":True,"vepCacheDir":str(d/"absent-vep")}))
    missing=d/"missing-vep"
    x=call(base+["run-original","--source",a.source,"--nextflow",a.runtime/"bin/nextflow","--samples",a.samples,"--amplicons",a.amplicons,"--reference",a.reference,"--settings",conf,"--runtime-dir",a.runtime,"--backend","userspace","--out",missing],d,"missing-vep.log")
    assert x==3
    r=(d/"missing-vep.log").read_text()+(missing/"WARNINGS.md").read_text();assert "115_GRCh37" in r
    results["missing_vep"]={"packaged_exit":x,"action_names_release_cache":True}
    with a.jar.open("rb") as f:h=hashlib.file_digest(f,"sha256").hexdigest()
    a.receipt.write_text(json.dumps({"status":"PASS","jar_sha256":h,"cases":results},indent=2)+"\n")

if __name__=="__main__":main()
