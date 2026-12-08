"""Compare exact tagged and packaged workflows, plus immutable example outputs, on identical inputs."""
import csv
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess as sp
import sys
from original_direct import profiles, merges
from original_setup import EXE,save,sha

def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def run(jar,d,op,opts):
    d.parent.mkdir(parents=True,exist_ok=True)
    if not d.is_dir():
        cmd=["java","-jar",str(jar),"expansionhunter-denovo","original-"+op,"--out",str(d),"--executable",str(EXE)]
        for k,v in opts.items():cmd+=["--"+k,str(v)]
        done=sp.run(cmd,capture_output=True)
        if done.returncode:raise RuntimeError(f"{d.name}: status {done.returncode}, see private {d}/WARNINGS.md: "+done.stderr.decode(errors="replace")[-900:])
    assert (d/"summary.tsv").is_file()
def compare_files(expected,actual):
    assert expected.is_file() and actual.is_file() and expected.read_bytes()==actual.read_bytes(),(expected,actual)
def warning(d,needle):
    assert needle.lower() in (d/"WARNINGS.md").read_text().lower(),(d,needle)
def compare(r,jar,digest):
    assert sha(jar)==digest
    cases=profiles(r);groups=merges(r);pack=r/"packaged"
    def one(item):
        name,(bam,ref,options)=item;d=pack/name
        run(jar,d,"profile",{"reads":bam,"reference":ref,**options})
        files=["str_profile.json","locus.tsv","motif.tsv"]+(["reads.tsv"] if "log-reads" in options else [])
        fixture=next((a for a in ("case-control","outlier") if name.startswith(a+"_")),None)
        for suffix in files:
            src=r/"direct"/name/("sample."+suffix);compare_files(src,d/"original"/src.name)
            if fixture:
                prefix=name.split("_",1)[1];compare_files(src,r/"source/examples"/fixture/"str-profiles"/(prefix+"."+suffix))
        row=read(d/"summary.tsv")[0]
        if name.startswith("sensitive_") or name.startswith("mapq100_"):warning(d,"ranges overlap")
        if name.startswith("human_"):warning(d,"0 anchored")
        return (fixture or name.split("_")[0],len(files),len(files) if fixture else 0,{k:int(row[k]) for k in ("profile_motifs","anchored_irrs","irr_pairs","locus_rows","motif_rows")})
    with ThreadPoolExecutor(4) as ex:stats=list(ex.map(one,cases.items()))
    group_stats={}
    for family,n,nreleased,counts in stats:
        acc=group_stats.setdefault(family,{"profiles":0,"identical_files":0,"released_files":0})
        acc["profiles"]+=1;acc["identical_files"]+=n;acc["released_files"]+=nreleased
        for k,v in counts.items():acc[k]=acc.get(k,0)+v
    results=[]
    for name,(ref,rows,opts) in groups.items():
        manifest=pack/("manifest-"+name+".tsv")
        alias=pack/"path with spaces";alias.mkdir(exist_ok=True)
        manifest_rows=[]
        for s,status,n in rows:
            path=alias/(n+" sample.json")
            if not path.exists():path.symlink_to(pack/n/"original/sample.str_profile.json")
            manifest_rows.append(f"{s}\t{status}\t{path.relative_to(pack)}")
        manifest.write_text("sample_id\tstatus\tpath\n"+"\n".join(manifest_rows)+"\n")
        d=pack/("merge-"+name);run(jar,d,"merge",{"manifest":manifest,"reference":ref,**opts})
        product="cohort.multisample_profile.json";expected=r/"direct"/("merge-"+name)/product
        compare_files(expected,d/"original"/product)
        if name in ("case-control","outlier"):
            compare_files(expected,r/"source/examples"/name/"example_dataset.multisample_profile.json")
        if name=="human-range":warning(d,"does not apply")
        if name=="no-evidence":warning(d,"0 motifs")
        raw=json.loads(expected.read_bytes());counts=raw["Counts"] or {}
        assert len(read(d/"summary.tsv"))==len(rows)
        results.append(dict(group=name,samples=len(rows),motifs=len(counts),regions=sum(len(c.get("RegionsWithIrrAnchors",{})) for c in counts.values()),anchored=sum(sum(by.values()) for c in counts.values() for by in c.get("RegionsWithIrrAnchors",{}).values()),pairs=sum(sum(c.get("IrrPairCounts",{}).values()) for c in counts.values()),identical_original_json=True,identical_deposited_json=name in ("case-control","outlier")))
    compare_files(pack/"merge-human/original/cohort.multisample_profile.json",pack/"merge-human-range/original/cohort.multisample_profile.json")
    save(r/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=digest,profiles=len(stats),merges=len(results),identical_profile_files=sum(x[1] for x in stats),exact_release_example_files=sum(x[2] for x in stats)+2,profile_groups=group_stats,merge_results=results,notes=["Six public GBR samples on producer-supplied hs37d5 chromosome 20 BAMs only. Case and control groups here are technical labels.","Default MAPQ thresholds 40 and 50, separately repeated at max-irr-mapq 100. Six genuine default profiles have paired IRR evidence and zero anchored IRRs.","All merge inputs were the packaged profiles reached via relative file paths containing spaces.","Raw read names and per-person measurements are retained privately."]))
if __name__=="__main__":
    os.umask(0o077);compare(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3])
