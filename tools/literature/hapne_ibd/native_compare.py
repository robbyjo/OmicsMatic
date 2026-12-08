"""Compare measured chromosome 22 calls, hap-IBD segments and arm bins on unmodified cohort data."""
import argparse
import collections
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import subprocess

ARM = "chr22.from16057417.to51193629"

def sha(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()

def command(args,log):
    with log.open("w") as out:
        subprocess.run(list(map(str,args)), stdout=out, stderr=subprocess.STDOUT,check=True)

def split_original(ref,work,python):
    for pop in ("CEU","FIN"):
        out=work/pop/"upstream"
        out.mkdir(parents=True,exist_ok=True)
        target=out/(ARM+".vcf.gz")
        if not target.exists():
            code="from hapne.convert.tools import split_vcf_in_parallel; import sys; split_vcf_in_parallel(38, sys.argv[1], sys.argv[2], sys.argv[3], 'grch37', 2)"
            command([python,"-c",code,ref/"chr22",out,ref/(pop+".keep")],work/pop/"original-split.log")
        if not target.is_file() or target.stat().st_size<10000: raise RuntimeError(f"Empty PLINK output, inspect {out}")

def input_rows(path):
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.startswith("##"):continue
            v=line.rstrip("\n\r").split("\t")
            if v[0]=="#CHROM": yield tuple(v[9:]);continue
            g=v[8].split(":").index("GT")
            yield (v[0],int(v[1]),v[2],v[3],v[4]),[s.split(":")[g] for s in v[9:]]

def compare_sites(left,right):
    a,b=input_rows(left),input_rows(right)
    ids=next(a)
    assert ids==next(b) and len(ids)==99
    sites=calls=het=0
    normalized_homo=0
    for x,y in itertools.zip_longest(a,b):
        if x is None or y is None or x[0]!=y[0]:
            raise ValueError(f"Marker mismatch {x[0] if x else None} {y[0] if y else None}")
        if len(x[1])!=len(ids) or len(y[1])!=len(ids):raise ValueError("Sample axis changed")
        sites+=1
        for g,h in zip(x[1],y[1],strict=True):
            # Hap-IBD treats homozygous diploid calls equivalently under both separators.
            if g!=h:
                if len(g)!=3 or len(h)!=3 or g[0]!=g[2] or g.replace("/","|")!=h.replace("/","|"):
                    raise ValueError(f"Different allele or heterozygote phase at {x[0]}")
                normalized_homo+=1
            het+=len(g)==3 and g[0]!=g[2];calls+=1
    if not sites:raise ValueError("No overlapping variants")
    return dict(samples=len(ids),sites=sites,diploid_calls=calls,heterozygous_calls=het,
                homozygous_separator_differences=normalized_homo,allele_or_phase_disagreements=0)

def detect(detector,vcf,genmap,dest):
    dest.mkdir(parents=True,exist_ok=False)
    prefix=dest/ARM
    command(["java","-Xmx2g","-jar",detector,"gt="+str(vcf),"map="+str(genmap),"out="+str(prefix),"nthreads=2"],dest/"detector.log")
    return {kind:dest/(ARM+"."+kind+".gz") for kind in ("ibd","hbd")}

def segments(path):
    with gzip.open(path,"rt") as f:
        return collections.Counter(tuple(line.rstrip().split("\t")) for line in f)

def analyze(args):
    r=args.ref;work=args.work;rows=[]
    jar=args.jar.resolve()
    for pop in ("CEU","FIN"):
        base=work/pop;prod=base/"native"
        command(["java","-Xmx1300m","-jar",jar,"hapne-ibd","split-vcf","--vcf",r/"chr22.vcf.gz",
                 "--build","grch37","--keep",r/(pop+".keep"),"--out",prod,"--no-config"],base/"native-split.log")
        assert len(list((prod/"vcf").glob("*.vcf.gz")))==39
        original=base/"upstream"/(ARM+".vcf.gz")
        native=prod/"vcf"/(ARM+".vcf.gz")
        checks=compare_sites(original,native)
        original_calls=detect(args.detector,original,args.genmap,base/"original-segments")
        native_calls=detect(args.detector,native,args.genmap,base/"java-split-segments")
        bins=[0]*40
        below=overflow=0
        counts={}
        for kind in ("ibd","hbd"):
            o=segments(original_calls[kind]);j=segments(native_calls[kind])
            if o!=j:raise ValueError(f"Different {kind} calls for {pop}: {sum((o-j).values())} missing, {sum((j-o).values())} extra")
            counts[kind]=o.total()
            for seg,n in o.items():
                cm=float(seg[7])
                if cm<3:below+=n;continue
                idx=int(cm*2)-1
                if 0<=idx<40:bins[idx]+=n
                else:overflow+=n
        assert sum(bins)>0
        for label,source in (("by-coordinate",["--ibd-file",native_calls["ibd"],"--hbd-file",native_calls["hbd"]]),
                             ("by-file",["--segments",base/"java-split-segments","--include-hbd","true","--missing-regions","empty"])):
            h=base/label
            command(["java","-Xmx512m","-jar",jar,"hapne-ibd","histogram","--build","grch37","--min-cm","3",*source,"--out",h,"--no-config"],base/(label+".log"))
            written=list((h/"HIST").glob("*.ibd.hist"))
            assert len(written)==39
            for file in written:
                vs=[row.split("\t") for row in file.read_text().splitlines()]
                assert len(vs)==40
                expect=bins if file.name==ARM+".ibd.hist" else [0]*40
                assert [int(row[2]) for row in vs]==expect
                assert all(float(row[0])==(i+1)/200 and float(row[1])==(i+2)/200 for i,row in enumerate(vs))
        rows.append(dict(cohort=pop,**checks,segment_counts=counts,below_3cm=below,outside_40_bins=overflow,
                         retained=sum(bins),histogram_bins=bins,validated_histogram_cells=2*39*40))
    result=dict(status="PASS",jar_sha256=sha(jar),chromosome_arm=ARM,genetic_map_sha256=sha(args.genmap),
                hap_ibd_jar_sha256=sha(args.detector),source_vcf_sha256=sha(r/"chr22.vcf.gz"),panels=rows)
    (work/"NATIVE-COMPARISON.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=("original","compare"))
    for key in ("ref","work","python","jar","genmap","detector"):p.add_argument("--"+key,type=Path,required=key in ("ref","work"))
    args=p.parse_args()
    if args.operation=="original":split_original(args.ref,args.work,args.python)
    else:analyze(args)
