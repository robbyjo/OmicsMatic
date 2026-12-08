"""Extract primary paired residuals in original read orientation from validated study BAM blocks."""
import argparse,collections,concurrent.futures,json,shlex
from pathlib import Path
import pysam
from study_inputs import complete_bam,write_fastq
from study_probe import request,sha

def run(root,paper,run,pilot):
    orig=root/"prefixes"/paper;d=json.loads((orig/(run+".json")).read_bytes());s=d["source"]
    b=(orig/(run+".bgzf-prefix")).read_bytes();assert sha(b)==s["sha256"]
    out=root/("pilots" if pilot else "controls")/paper/run;out.mkdir(parents=True,exist_ok=True)
    if (out/"control.json").exists():return json.loads((out/"control.json").read_bytes())
    warning=None
    if not pilot:
        old=root/"measured"/paper/run/"source.bgzf-prefix"
        try:
            if old.exists():
                fresh=old.read_bytes();r=dict(source=s["source"],sha256=sha(fresh),bytes=len(fresh),previous_http_checked=True)
            else:fresh,r=request(s["source"],4<<20,24)
            assert fresh.startswith(b);b,s=fresh,r
        except Exception as e:warning="Larger range unavailable: "+type(e).__name__+". Verified pilot prefix used."
    (out/"source.bgzf-prefix").write_bytes(b);complete_bam(b,out/"source-prefix.bam")
    prog=[dict(p.split(":",1) for p in line.split("\t")[1:] if ":" in p) for line in d["program_lines"]]
    pg=[v for v in prog if v.get("PN","").lower()=="leehom"];args={}
    if pg:
        cmd=shlex.split(pg[-1]["CL"]);args={flag:cmd[cmd.index(flag)+1] for flag in ["-f","-s","-c"]}
        args.update(ancientdna="--ancientdna" in cmd,allowMissing="--allowMissing" in cmd,revision=pg[-1]["VN"])
    elif paper=="P071":raise ValueError("Missing historical program")
    waiting={};complete=set();pairs=[];obs=collections.Counter();lens=collections.Counter()
    with pysam.AlignmentFile(out/"source-prefix.bam","rb",check_sq=False) as bf:
        for r in bf:
            obs["total_records"]+=1
            if r.is_secondary or r.is_supplementary:continue
            if not r.is_paired:
                obs["singletons"]+=1;obs["singletons_ge30"]+=r.query_length>=30;lens[r.query_length]+=1;continue
            obs["paired_records"]+=1
            if r.is_qcfail or r.is_duplicate:continue
            key=(r.get_tag("RG") if r.has_tag("RG") else "",r.query_name);a=waiting.pop(key,None)
            if a is None:waiting[key]=r;continue
            if key in complete or a.is_read1==r.is_read1:obs["ambiguous"]+=1;continue
            if not a.is_read1:a,r=r,a
            complete.add(key)
            if len(pairs)>=512:continue
            fq=[]
            for m in (a,r):
                seq=m.get_forward_sequence().encode("ascii");q=m.get_forward_qualities();assert q is not None and len(seq)==len(q) and max(q)<=93
                fq.append((b"@"+m.query_name.encode("ascii"),seq,b"+",bytes(v+33 for v in q)))
            pairs.append(fq)
    for i in range(2):write_fastq(out/f"R{i+1}.fastq",[v[i] for v in pairs])
    (out/"args.json").write_text(json.dumps(args,indent=2))
    result=dict(status="PASS" if pairs else "NO_COMPLETE_PAIRS",paper=paper,run=run,source=s,pairs=len(pairs),complete_pairs_in_prefix=len(complete),observed=dict(obs),singleton_lengths=dict(sorted(lens.items())),warning=warning,historical_revision=args.get("revision"),input_sha256={f"R{i}":sha((out/f"R{i}.fastq").read_bytes()) for i in [1,2]})
    (out/"control.json").write_text(json.dumps(result,indent=2)+"\n");return result
def main(root,pilot):
    spec={"P025":["ERR13475327"],"P071":["HRR2726720"]} if pilot else {"P025":[f.stem for f in sorted((root/"prefixes/P025").glob("*.json"))],"P071":["HRR2726600","HRR2726630","HRR2726645","HRR2726705","HRR2726720"]}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        todo=[ex.submit(run,root,p,i,pilot) for p,ids in spec.items() for i in ids]
        for f in concurrent.futures.as_completed(todo):
            r=f.result();print(r["paper"],r["run"],r["pairs"],flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("--pilot",action="store_true")
    a=p.parse_args();main(a.root,a.pilot)
