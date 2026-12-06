"""Exercise original R non-estimable fits, invalid model settings and missing prerequisites."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

def call(args,cwd,log):
    with (cwd/log).open("wb") as f:r=subprocess.run([str(s) for s in args],cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
    return r.returncode

def link_input(source, storage, alias):
    try:
        os.link(source, storage)
    except OSError:
        shutil.copyfile(source, storage)
    alias.symlink_to(os.path.relpath(storage, alias.parent))
    assert alias.resolve() == storage and not storage.suffix

def input_aliases(a, base, directory):
    root=directory/"aliases";root.mkdir()
    storage=directory/"objects";storage.mkdir()
    with a.samples.open(newline="") as f:
        rows=list(csv.DictReader(f,delimiter="," if a.samples.suffix==".csv" else "\t"))[:4]
    with (storage/"sheet").open("x",newline="") as f:
        writer=csv.writer(f);writer.writerow(["ID","Sample","BAM"])
        for i,row in enumerate(rows):
            alias="reads-"+str(i)+".bam"
            bam=a.samples.parent/row.get("BAM",row["ID"]+".bam")
            link_input(bam,storage/("bam"+str(i)),root/alias)
            ext=".bai" if i<2 else ".csi"
            index=(root/alias).with_suffix(ext) if i%2==0 else Path(str(root/alias)+ext)
            if i<2:
                original=next(p for p in (bam.with_suffix(".bai"),Path(str(bam)+".bai")) if p.is_file())
                link_input(original,storage/("index"+str(i)),index)
            else:
                physical=storage/("index"+str(i))
                subprocess.run(["samtools","index","-c","-o",physical,bam],check=True)
                index.symlink_to(os.path.relpath(physical,index.parent))
            writer.writerow([row["ID"],row["Sample"],alias])
    (root/"samples.csv").symlink_to("../objects/sheet")
    link_input(a.reference,storage/"fasta",root/"reference.fa")
    link_input(Path(str(a.reference)+".fai"),storage/"fai",root/"reference.fa.fai")
    link_input(a.reference.with_suffix(".dict"),storage/"dict",root/"reference.dict")
    with a.amplicons.open(newline="") as f,(root/"panel.tsv").open("x",newline="") as out:
        rd=csv.reader(f,delimiter="\t");wr=csv.writer(out,delimiter="\t",lineterminator="\n")
        for i,row in enumerate(rd):
            if i==9:break
            wr.writerow(row)
    (storage/"settings").write_text(json.dumps({"vepAnnotation":False}))
    (root/"settings.json").symlink_to("../objects/settings")
    target=directory/"alias-result"
    cmd=base+["run-original","--source",a.source,"--nextflow",a.runtime/"bin/nextflow","--samples",root/"samples.csv","--amplicons",root/"panel.tsv","--reference",root/"reference.fa","--settings",root/"settings.json","--runtime-dir",a.runtime,"--backend","userspace","--out",target]
    status=call(cmd,directory,"alias.log")
    if status:raise ValueError("The real aliased workflow failed with "+str(status))
    result=json.loads((target/"original-result.json").read_text())
    verified=json.loads((target/"input-sha256.json").read_text())
    inputs=list(root.glob("*.bam"))+list(root.glob("*.bai"))+list(root.glob("*.csi"))+[root/n for n in ("samples.csv","reference.fa","reference.fa.fai","reference.dict","settings.json")]
    for f in inputs:
        with f.open("rb") as stream:
            assert verified[str(f)]==hashlib.file_digest(stream,"sha256").hexdigest()
    assert result["libraries"]==len(rows) and result["completed"]==result["tasks"]>0
    with (target/"trace.tsv").open(newline="") as stream:
        extracted=sum(t["name"].startswith("extract_amplicon_regions (") and t["status"]=="COMPLETED" and t["exit"]=="0" for t in csv.DictReader(stream,delimiter="\t"))
    assert extracted>=len(rows)
    return {"packaged_exit":status,"source_tasks_completed":result["completed"],"genuine_extraction_tasks":extracted,"libraries":len(rows),"input_alias_digests_verified":len(inputs),"vcf_files":len(list((target/"vcf").glob("*.vcf"))),"source_index_naming_forms":["stem.bai","name.bam.bai","stem.csi","name.bam.csi"][:len(rows)]}

def missing_index(a,base,d):
    source=d/"aliases";missing=d/"missing-index-input";missing.mkdir()
    os.link((source/"reads-0.bam").resolve(),missing/"unindexed.bam")
    sheet=missing/"samples.csv";sheet.write_text("ID,Sample,BAM\nA,Control,unindexed.bam\n")
    out=d/"missing-index-result"
    status=call(base+["run-original","--source",a.source,"--nextflow",a.runtime/"bin/nextflow","--samples",sheet,"--amplicons",source/"panel.tsv","--reference",source/"reference.fa","--runtime-dir",a.runtime,"--backend","userspace","--out",out],d,"missing-index.log")
    assert status==3 and "samtools index" in (out/"WARNINGS.md").read_text()
    return {"packaged_exit":status,"action_to_restore_or_build_index":True}

def timeout_control(a, base, directory, counts):
    script=directory/"slow-rscript";marker=directory/"timeout-entered"
    script.write_text("#!/usr/bin/env python3\nimport os,pathlib,sys,time\n"
        +"if '-e' in sys.argv: os.execv("+repr(str(a.runtime/"bin/Rscript"))+",sys.argv)\n"
        +"pathlib.Path("+repr(str(marker))+").write_text(str(os.getpid()))\ntime.sleep(180)\n")
    script.chmod(0o700)
    target=directory/"timeout-result"
    code=call(base+["fit-noise-original","--source",a.source,"--rscript",script,"--pileup-counts",counts,"--timeout-seconds","30","--out",target],directory,"timeout.log")
    allowed={"WARNINGS.md","manifest.yaml","analysis-status.json","runtime.log","runtime-error.txt"}
    names={x.name for x in target.iterdir()}
    assert marker.is_file() and code==2 and names<=allowed and "WARNINGS.md" in names
    assert not any(x.is_symlink() or not x.is_file() for x in target.iterdir())
    assert not list(directory.glob(".omicsmatic-ampliconseq-runtime-*"))
    assert not Path("/proc",marker.read_text()).exists()
    assert "timeout" in (target/"WARNINGS.md").read_text().lower()
    return {"packaged_exit":code,"worker_reached_model":True,"owned_process_exited":True,"published_diagnostic_files":sorted(names),"temporary_files_or_links_published":0}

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
    results["aliased_input"]=input_aliases(a,base,d)
    results["missing_bam_index"]=missing_index(a,base,d)
    results["forced_timeout"]=timeout_control(a,base,d,counts)
    with a.jar.open("rb") as f:h=hashlib.file_digest(f,"sha256").hexdigest()
    a.receipt.write_text(json.dumps({"status":"PASS","jar_sha256":h,"cases":results},indent=2)+"\n")

if __name__=="__main__":main()
