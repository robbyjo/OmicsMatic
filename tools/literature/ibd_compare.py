"""Run independent Browning programs and compare full IBD, HBD and posterior endpoint tables."""
import argparse
from bisect import bisect_right
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import random
import subprocess


def gzrows(path):
    with gzip.open(path,"rt",encoding="utf8") as f:
        return [tuple(line.rstrip("\n").split("\t")) for line in f]


def known_pair(root):
    rng=random.Random(4105)
    vcf=root/"planted.vcf"
    with vcf.open("w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\n")
        for i in range(401):
            shared,x,y,h,z,w=[rng.randrange(2) for _ in range(6)]
            genotypes=[f"{shared}|{x}",f"{y}|{shared}",f"{h}|{h}",f"{z}|{w}"]
            f.write(f"1\t{1+i*10000}\trs{i}\tA\tG\t.\tPASS\t.\tGT\t"+"\t".join(genotypes)+"\n")
    m=root/"planted.map"
    m.write_text("1 . 0 1\n1 . 4 4000001\n",encoding="utf8")
    return vcf,m


def map_function(path):
    records=[s.split() for s in path.read_text().splitlines() if s.strip()]
    x=[int(r[3]) for r in records]
    y=[float(r[2]) for r in records]
    def cm(bp):
        i=max(0,min(len(x)-2,bisect_right(x,bp)-1))
        return y[i]+(y[i+1]-y[i])*(bp-x[i])/(x[i+1]-x[i])
    return cm


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixtures",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("jar",type=Path)
    p.add_argument("home",type=Path)
    p.add_argument("--java",default="java")
    args=p.parse_args()
    out=args.out.resolve()
    out.mkdir()
    jar=args.jar.resolve()
    home=args.home.resolve()
    fixtures=args.fixtures.resolve()
    report={"detect":{},"refine":{},"controls":{}}
    def launch(command,expected):
        r=subprocess.run(list(map(str,command)),capture_output=True,text=True,errors="replace")
        assert r.returncode==expected,(command,r.stdout[-250:],r.stderr[-1200:])
    def packaged(name,method,settings,expected=0):
        folder=out/("package-"+name)
        launch([args.java,"-jar",jar,"ibd-tools","--method",method,*settings,"--out",folder],expected)
        if expected:
            assert (folder/"WARNINGS.md").exists() and not (folder/"results").exists()
        return folder
    def upstream(name,program,settings):
        prefix=out/("direct-"+name)
        launch([args.java,"-Xmx1024m","-jar",home/(program+".jar"),*settings,"nthreads=1","out="+str(prefix)],0)
        return prefix
    def inputs(sample):
        if sample=="planted":
            return planted
        if sample=="ceu-array":
            return fixtures/"ceu-array.vcf.gz",fixtures/"ceu.map"
        return fixtures/(sample+".vcf.gz"),fixtures/(sample+".map")
    def detect(name,sample,profile,oracle,extra=()):
        vcf,mapfile=inputs(sample)
        base=["--vcf",vcf,"--map",mapfile,"--home",home]
        folder=packaged(name,"detect",[*base,"--profile",profile,*extra])
        prefix=upstream(name,"hap-ibd",["gt="+str(vcf),"map="+str(mapfile),*oracle])
        between=gzrows(folder/"results/segments.ibd.gz")
        within=gzrows(folder/"results/segments.hbd.gz")
        for data,kind in [(between,"ibd"),(within,"hbd")]:
            assert Counter(data)==Counter(gzrows(Path(str(prefix)+"."+kind+".gz")))
        cm=map_function(mapfile)
        error=max((abs(cm(int(r[6]))-cm(int(r[5]))-float(r[7])) for r in between+within),default=0)
        assert error<0.0006,(name,error)
        report["detect"][name]=dict(ibd=len(between),hbd=len(within),all_direct_rows_equal=True,
                                    maximum_length_error_cm=error,profile=profile)
        if profile=="population-3cm":
            filtered=gzrows(folder/"results/filtered.ibd.gz")
            assert Counter(filtered)==Counter(r for r in between if float(r[7])>=3)
            report["detect"][name]["retained_3cm"]=len(filtered)
        return folder,between,within
    def refine(name,sample,segment_file,profile,settings,oracle):
        vcf,mapfile=inputs(sample)
        folder=packaged(name,"refine",["--vcf",vcf,"--map",mapfile,"--segments",segment_file,
                                       "--home",home,"--profile",profile,*settings])
        prefix=upstream(name,"ibd-ends",["gt="+str(vcf),"map="+str(mapfile),"ibd="+str(segment_file),*oracle])
        data=gzrows(folder/"results/segments.ibd.gz")
        direct=gzrows(Path(str(prefix)+".ibd.gz"))
        assert data[0]==direct[0] and Counter(data[1:])==Counter(direct[1:])
        warnings=(folder/"WARNINGS.md").read_text() if (folder/"WARNINGS.md").exists() else ""
        log=Path(str(prefix)+".log").read_text()
        for line in log.splitlines():
            if "Recommendation:" in line:
                assert line.strip() in warnings
        report["refine"][name]=dict(rows=len(data)-1,columns=len(data[0]),all_direct_rows_equal=True,
                                    recommendation_forwarded="Recommendation:" in warnings,
                                    input_rows=len(gzrows(segment_file)),profile=profile)
    planted=known_pair(out)
    oracle=["min-mac=1","min-markers=20"]
    _,between,within=detect("planted","planted","default",oracle,["--min-mac","1","--min-markers","20"])
    def has(rows,a,b):
        return any({(r[0],r[1]),(r[2],r[3])}=={a,b} and r[5:7]==("1","4000001") for r in rows)
    assert has(between,("A","1"),("B","2")) and has(within,("C","1"),("C","2"))
    report["controls"]["known_haplotypes_and_endpoints"]=True
    detect("official-hap","hap","default",[])
    base,_,_=detect("official-ends","ends","default",[])
    refine("official","ends",base/"results/segments.ibd.gz","default",["--quantiles","0.5,0.95"],["quantiles=0.5,0.95"])
    for suffix,seed,ext,markers in [("1",1,.5,80),("1-2",.5,.3,60),("1-3",.3,.15,45),("1-4",.3,.15,45),("1-5",.05,.02,20)]:
        detect("family-"+suffix,"ends","families-"+suffix,[f"min-seed={seed}",f"min-extend={ext}",f"min-output={seed}","min-mac=6",f"min-markers={markers}"])
    detect("ancient","ends","ancient-comparison",["min-seed=0.1","min-extend=0.05","max-gap=500000"])
    uk,_,_=detect("ceu-ukbb-settings","ceu","ukbb",["min-seed=1.8","min-extend=0.5","min-output=1.8","min-mac=2"])
    pop,all_pop,_=detect("ceu-population","ceu","population-3cm",[])
    native=packaged("filter","filter",["--segments",pop/"results/segments.ibd.gz","--min-reported-cm","3"])
    assert Counter(gzrows(native/"results/filtered.ibd.gz"))==Counter(r for r in all_pop if float(r[7])>=3)
    report["controls"]["native_filter_on_real_data"]=True
    refine("ceu-ukbb","ceu",uk/"results/segments.ibd.gz","ukbb",["--chrom","22","--quantiles","0.5,0.95"],["chrom=22","err=0.0003","quantiles=0.5,0.95"])
    array,segments,_=detect("ceu-array-ukbb-settings","ceu-array","ukbb",["min-seed=1.8","min-extend=0.5","min-output=1.8","min-mac=2"])
    assert len(segments)>0
    arrpop,_,_=detect("ceu-array-population","ceu-array","population-3cm",[])
    assert gzrows(arrpop/"results/filtered.ibd.gz")
    refine("ceu-array-ukbb","ceu-array",array/"results/segments.ibd.gz","ukbb",["--chrom","22","--quantiles","0.5,0.95"],["chrom=22","err=0.0003","quantiles=0.5,0.95"])
    refine("topmed-settings","ends",base/"results/segments.ibd.gz","topmed",[],["err=0.00015"])
    refine("sampled-50k","ends",base/"results/segments.ibd.gz","simulation-50k",["--nsamples","2","--seed","19"],["ne=50000","nsamples=2","seed=19"])
    exclusions=out/"exclude.txt"
    exclusions.write_text("msp_11\n")
    refine("excluded","ends",base/"results/segments.ibd.gz","default",["--exclude-samples",exclusions],["excludesamples="+str(exclusions)])
    no,between,within=detect("no-segments","planted","default",["min-output=80"],["--min-output","80"])
    assert not between and not within and "No between-individual" in (no/"WARNINGS.md").read_text()
    report["controls"]["empty_result_warned"]=True
    bad=out/"malformed.ibd"
    bad.write_text("a 1 a 1 1 10 20 1\n")
    packaged("bad-pair","filter",["--segments",bad,"--min-reported-cm","3"],2)
    packaged("missing-jar","detect",["--home",out],3)
    wrong=out/"wrong";wrong.mkdir();(wrong/"hap-ibd.jar").write_bytes(b"wrong")
    packaged("wrong-jar","detect",["--home",wrong],3)
    report["controls"]["bad_pair_missing_and_wrong_runtime"]=[2,3,3]
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
