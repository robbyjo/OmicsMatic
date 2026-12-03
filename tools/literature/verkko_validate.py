"""Exercise the published Verkko Java entry points and their failure modes on Linux."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
from pathlib import Path
import subprocess

ROOT = Path.cwd()


def run(args,out,expect=0):
    dest=ROOT/out
    if dest.exists():
        raise ValueError(f"Validation requires a fresh output directory: {dest}")
    cmd=["java","-Xmx512m","-jar",str(ROOT/"omicsmatic-0.4.1.jar"),"verkko",*map(str,args),"--out",str(dest)]
    with Path(str(dest)+".log").open("w") as log:
        proc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
    if proc.returncode!=expect or (dest/"results").is_dir()!=(expect==0):
        raise RuntimeError(f"{out}: expected exit {expect}, observed {proc.returncode}. Inspect {dest}.log")
    if expect and not (dest/"WARNINGS.md").stat().st_size:
        raise ValueError(f"{out}: missing actionable diagnostic")
    return proc.returncode


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix",type=Path,help="parent directory of the two versioned environments")
    parser.add_argument("--stage",choices=["all","assemblies","phasing","controls"],default="all")
    args=parser.parse_args()
    prefix=args.prefix.resolve()
    def assembly(edition,work):
        return ["--method","assemble","--edition",edition,"--home",prefix/edition,
                "--work",ROOT/work,"--local-cpus",8,"--local-memory",32]
    def k12(version,tag):
        o=assembly(version,"k12-"+tag+"-work")
        if tag=="131":
            o+=["--hifi",ROOT/"ecoli_hifi_subset24x.fastq.gz","--nano",ROOT/"ecoli_ont_subset50x.fastq.gz"]
        else:
            sheet=ROOT/"k12-reads.tsv"
            content="type\tpath\nhifi\tecoli_hifi_subset24x.fastq.gz\nnano\tecoli_ont_subset50x.fastq.gz\n"
            if sheet.exists():
                if sheet.read_text()!=content:
                    raise ValueError("Existing library sheet differs")
            else:
                sheet.write_text(content)
            o+=["--reads",sheet]
        return o
    def stats(name):
        return run(["--method","stats","--fasta",ROOT/(name+".fna.gz")],name+"-stats")
    def trio(folder):
        return assembly("1.3.1",folder+"/work")+["--hifi",ROOT/folder/"hifi.fa","--nano",ROOT/folder/"nano.fa",
                "--hap1",ROOT/folder/"parent1.meryl","--hap2",ROOT/folder/"parent2.meryl"]
    k131=k12("1.3.1","131")
    k20=k12("2.0","20")
    with ThreadPoolExecutor(max_workers=5) as pool:
        jobs=[]
        if args.stage in ("all","assemblies"):
            jobs.extend(pool.submit(stats,s) for s in ("C57","CAST"))
            jobs.extend(pool.submit(run,cmd,dest,rc) for cmd,dest,rc in (
                (k131,"k12-131-package",0),(k20,"k12-20-package",0),(trio("trio2"),"trio2/package",2)))
        if args.stage in ("all","phasing"):
            jobs.append(pool.submit(run,trio("trio3"),"trio3/package"))
        for job in jobs:
            job.result()
    if args.stage not in ("controls","all"):
        return
    controls={}
    controls["missing_runtime"]=run(["--method","assemble","--edition","1.3.1","--home",ROOT/"absent"],"control-missing",3)
    controls["wrong_version"]=run(["--method","assemble","--edition","1.3.1","--home",prefix/"2.0"],"control-edition",3)
    controls["resume_equal"]=run(k131+["--resume","true"],"control-resume")
    controls["resume_changed"]=run(["2.0" if v=="1.3.1" else prefix/"2.0" if v==prefix/"1.3.1" else v for v in k131]+
                                   ["--resume","true"],"control-changed",2)
    with (ROOT/"k12-131-work/.lock").open("r+") as lock:
        fcntl.lockf(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        controls["active_work"]=run(k131+["--resume","true"],"control-locked",2)
    if (ROOT/"k12-131-package/results/assembly.fasta").read_bytes() != (ROOT/"control-resume/results/assembly.fasta").read_bytes():
        raise ValueError("Resumed assembly changed")
    (ROOT/"controls.json").write_text(json.dumps(controls,indent=2)+"\n")


if __name__=="__main__":
    main()
