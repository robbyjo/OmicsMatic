"""Verify the packaged original against independent source fits, histogram products and simulated truth."""
import argparse,csv,hashlib,json,math,os,subprocess
from pathlib import Path
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def run(cmd,cwd,log,status=0):
    with log.open("wb") as f:q=subprocess.run([str(x) for x in cmd],cwd=cwd,stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,MPLBACKEND="Agg",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1"))
    if q.returncode!=status:raise RuntimeError((log.name,status,q.returncode,log.read_text()[-1100:]))
def table(f):
    with f.open() as p:return list(csv.DictReader(p))
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("jar",type=Path);a.add_argument("--extra",action="store_true");args=a.parse_args();r=args.root.resolve();j=args.jar.resolve();p=r/("pkg-"+sha(j)[:12]);p.mkdir(exist_ok=True)
    py=Path.home()/".local/opt/omicsmatic/hapne/1.20240807/bin/python";base=["java","-jar",j,"hapne-ibd"]
    hist=r/"src/tests/files/const_test_ibd/IBD";raw=r/"src/tests/files/const_test_ibd/FastSMC"
    ref=r/"direct";tests={};arms=[x.name for x in sorted(hist.glob("*.hist"))];assert len(arms)==39
    def histcase(label,inputs,cm,missing):
        out=p/label
        if not out.exists():run([*base,"original-hist","--segments",inputs,"--cm-column",cm,"--missing-regions",missing,"--out",out],r,p/(label+".log"))
        sr=ref/label/"HIST";ar=out/"original/HIST"
        assert sorted(f.name for f in sr.glob("*.hist"))==sorted(arms)
        for n in arms:assert (ar/n).read_bytes()==(sr/n).read_bytes()
        with (out/"original/qualification.json").open() as f:info=json.load(f)
        tests[label]=dict(identical_histogram_files=39,identical_bins=39*40,original_source_segment_shards=len(info["inputs"]),counted_segments=info["binned_segments"])
    histcase("hist",raw,"10","empty")
    name=next(n for n in arms if n.startswith("chr1.from752721"))
    supplied=[int(l.split()[2]) for l in (hist/name).read_text().splitlines()]
    generated=[int(l.split()[2]) for l in (p/"hist/original/HIST"/name).read_text().splitlines()]
    tests["deposited_first_arm"]={"name":name,"matching_bins":sum(x==y for x,y in zip(supplied,generated)),"source_histogram_total":sum(supplied),"regenerated_total":sum(generated),"all_bins_match":supplied==generated}
    profiles=[("fixed",hist,256,"fixed",10,[]),("regularised",hist,256,"regularised",10,[])]
    if args.extra:
        md=json.loads((r/"bottleneck-source.json").read_text());histcase("bottleneck-hist",r/"true-ibd-arms","7","fail")
        profiles.extend([("bottleneck-"+mode,ref/"bottleneck-hist/HIST",md["census"]["haplotype_identifiers"]//2,mode,10,[]) for mode in ("fixed","regularised")])
        profiles.append(("bottleneck-default100",ref/"bottleneck-hist/HIST",md["census"]["haplotype_identifiers"]//2,"regularised",100,[]))
    for label,input_folder,n,mode,boots,other in profiles:
        out=p/label
        if not out.exists():run([*base,"original","--histograms",input_folder,"--sample-size",n,"--mode",mode,"--bootstraps",boots,"--seed","25180","--out",out,*other],r,p/(label+".log"))
        source=ref/label/"HapNe";pack=out/"original/HapNe";same={}
        for f in ["hapne.csv","hapne.boot"]:
            same[f]=sha(source/f);assert same[f]==sha(pack/f),(label,f)
        traj=table(pack/"hapne.csv");draws=[list(map(float,l.split())) for l in (pack/"hapne.boot").read_text().splitlines()]
        assert len(draws)==boots and all(len(b)==len(draws[0]) for b in draws)
        record=dict(mode=mode,diploid_samples=n,identical_products=same,generations=len(traj),bootstrap_replicates=len(draws),bootstrap_generations=len(draws[0]),median_range=[min(int(x["Q0.5"]) for x in traj),max(int(x["Q0.5"]) for x in traj)])
        if label in ("fixed","regularised"):
            error=[float(x["Q0.5"])/20000-1 for x in traj];record.update(target_haploid_effective_size=20000,mean_signed_relative_error=sum(error)/len(error),mean_absolute_relative_error=sum(map(abs,error))/len(error),upstream_one_sided_test_pass=sum(error)/len(error)<.01)
        tests[label]=record
    (r/"ORIGINAL-COMPARISON.json").write_text(json.dumps(dict(status="PASS",release="1.20240807",jar_sha256=sha(j),source_tests=tests),indent=2)+"\n")
if __name__=="__main__":main()
