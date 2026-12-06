"""Run genuine Broad WARP releases and the packaged interface on identical locally staged inputs."""
import argparse
import concurrent.futures
import json
import os
from pathlib import Path
import shutil
import subprocess

REVISIONS={"3.0.0":"02febb52a10c859918760a38b15fac6f7ef3eeea","3.0.4":"6d22b41e75a0486f5d15a183d40e5ba1053de33e"}
EXOME="pipelines/broad/dna_seq/germline/single_sample/exome"
FULL="pipelines/broad/dna_seq/germline/variant_calling/VariantCalling.wdl"


def task(root, version, name, args):
    work=root/"work"; orig=work/("direct-"+version)
    engine=args.runtime/"engines/85";conf=args.runtime/"backend-v1/backend.conf"
    entry="check-contamination" if name=="check-contamination-all" else name
    if name in ["validate-exome","validate-task"]:
        entry="exome" if name=="validate-exome" else "haplotype-caller"
    inp=orig/(name+".json")
    if name=="check-contamination-all":
        data=json.loads((orig/"check-contamination.json").read_text())
        all_bam=work/"population/NA12878.all-exome-marker-reads.bam"
        assert all_bam.exists() and Path(str(all_bam)+".bai").exists()
        data.update({"WarpTask.input_bam":str(all_bam),"WarpTask.input_bam_index":str(all_bam)+".bai"})
        inp.write_text(json.dumps(data,indent=2))
    if name=="merge-vcfs":
        workflow=json.loads((orig/"c-bam-to-gvcf/metadata.json").read_text())
        calls=sorted(workflow["calls"]["VariantCalling.HaplotypeCallerGATK4"],key=lambda c:c["shardIndex"])
        assert len(calls)==2 and all(c["returnCode"]==0 for c in calls)
        data={"WarpTask.preemptible_tries":0,"WarpTask.output_vcf_name":"two-shards.g.vcf.gz"}
        for suffix,key in [("input_vcfs","output_vcf"),("input_vcfs_indexes","output_vcf_index")]:
            data["WarpTask."+suffix]=[c["outputs"][key] for c in calls]
        inp.write_text(json.dumps(data,indent=2))
    if args.mode=="direct":
        cwd=orig/("c-"+name);cwd.mkdir(exist_ok=False)
        wdl=orig/(FULL if entry=="bam-to-gvcf" else entry+".wdl")
        cmd=["java","-XX:ActiveProcessorCount=2","-Xmx2g","-Dconfig.file="+str(conf),"-jar",str(engine/"cromwell-85.jar"),"run",str(wdl),"-i",str(inp),"-m","metadata.json"]
        logfile=cwd/"log.txt"
    else:
        cwd=work
        out=work/(args.label+"-"+version+"-"+name)
        if name.startswith("validate-"):
            cmd=["java","-XX:ActiveProcessorCount=2","-jar",str(args.jar),"warp-exome","validate-original","--entry",entry,"--womtool-jar",str(engine/"womtool-85.jar"),"--release",version,"--out",str(out)]
            if name=="validate-exome":
                inp=work/("warp-"+REVISIONS[version])/EXOME/"test_inputs/Scientific/D5327.NA12878.json"
                cmd+=["--inputs",str(inp)]
        else:
            cmd=["java","-XX:ActiveProcessorCount=2","-jar",str(args.jar),"warp-exome","run-original","--release",version,"--entry",entry,
                 "--inputs",str(inp),"--config",str(conf),"--cromwell-jar",str(engine/"cromwell-85.jar"),"--out",str(out)]
        logfile=work/(out.name+".log")
    with logfile.open("xb") as log:p=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,cwd=cwd)
    return dict(release=version,entry=name,mode=args.mode,exit=p.returncode)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True);ap.add_argument("--runtime",type=Path,required=True);ap.add_argument("--jar",type=Path)
    ap.add_argument("--mode",choices=["direct","packaged"],required=True);ap.add_argument("--label",default="pack")
    ap.add_argument("--entries",nargs="+",required=True)
    ap.add_argument("--releases",nargs="+",default=list(REVISIONS));ap.add_argument("--jobs",type=int,default=2);ap.add_argument("--ledger",type=Path,required=True)
    a=ap.parse_args()
    requests=[(v,t) for t in a.entries for v in a.releases]
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
        results=list(pool.map(lambda pair:task(a.root,*pair,a),requests))
    a.ledger.write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":main()
