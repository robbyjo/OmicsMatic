"""Check the build on public P103 alleles and score all published variants using the GRCh37 author source."""
import concurrent.futures as cf
import collections
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from original_data import fetch, linear_index, bgzf_lines

root=Path(sys.argv[1]).resolve()
p=root/"P103";p.mkdir(exist_ok=True)
study=p/"study-alleles.tsv"
if not study.exists():shutil.copyfile(sys.argv[2],study)
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
assert sha(study)==sha(Path(sys.argv[2]))
with study.open() as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
keys={(r["chrom"],int(r["pos"]),r["ref"],r["alt"]):r["scores"] for r in rows}
assert len(keys)==len(rows)==25472
def allele_sort(k):return (int(k[0]) if k[0].isdigit() else 23 if k[0]=="X" else 24 if k[0]=="Y" else 25,*k[1:])
def scores(raw):return [float(x) for x in raw.split(";") if x and x not in (".","NA","nan")]
def classify(raw,val):
    hist=scores(raw)
    if hist and val is not None:
        d=max(abs(h-float(val)) for h in hist)
        return ("both-within-1e-6" if d<=1e-6 else "both-disagree"),d
    if hist:return "study-only",None
    return ("author-only" if val is not None else "both-absent"),None
index={}
for build in ("GRCh37","GRCh38"):
    fi=p/(build+".tbi")
    if not fi.exists():fi.write_bytes(fetch(build+".tbi",0,1048575))
    index[build]=linear_index(fi.read_bytes())
# Select a fixed 2nd-percentile, median and 98th-percentile allele in each chromosome among study-scored loci.
sub=[]
for c in sorted(set(k[0] for k in keys)):
    group=sorted(k for k,raw in keys.items() if k[0]==c and scores(raw))
    if group:sub.extend([group[int((len(group)-1)*f)] for f in (.02,.5,.98)])
sub=list(dict.fromkeys(sub))
def one(args):
    build,k=args
    c,pos,ref,alt=k
    lin=index[build].get(c,())
    off=lin[(pos-1)>>14] if (pos-1)>>14<len(lin) else 0
    if not off:return build,k,None
    start=off>>16
    size=549233261 if build=="GRCh37" else 547670366
    ls=bgzf_lines(fetch(build,start,min(start+128*1024-1,size-1)),off&65535)
    wanted="\t".join(map(str,k))+"\t"
    for line in ls:
        if line.startswith(wanted):return build,k,line.split("\t")[4]
    # Assert we crossed the query, or reached the last block/file.
    assert any(l.split("\t")[0]!=c or int(l.split("\t")[1])>pos for l in ls if len(l.split("\t"))==5 and not l.startswith("#")) or start+128*1024>=size,(build,k)
    return build,k,None
build_summary={}
if not (p/"build-comparison.tsv").exists():
    with cf.ThreadPoolExecutor(10) as pool:
        hits=list(pool.map(one,[(b,k) for b in index for k in sub]))
    with (p/"build-comparison.tsv").open("w") as f:
        f.write("build\tchrom\tpos\tref\talt\tsource\tstatus\n")
        for b,k,v in hits:f.write("\t".join(map(str,[b,*k,v or "",classify(keys[k],v)[0]]))+"\n")
with (p/"build-comparison.tsv").open() as f:
    for row in csv.DictReader(f,delimiter="\t"):
        build_summary.setdefault(row["build"],collections.Counter())[row["status"]]+=1
print("source-build concordance",build_summary,flush=True)
# The intervals needed for efficient independent HTSlib lookups span coding loci genome-wide.
# Estimate the compressed-range union using 128 KiB read windows for all alleles.
bounds=[]
for c,pos,_,_ in keys:
    lin=index["GRCh37"].get(c,())
    if (pos-1)>>14<len(lin):
        offset=lin[(pos-1)>>14]>>16
        if offset:bounds.append((offset,min(offset+128*1024,549233261)))
merged=[]
for a,b in sorted(bounds):
    if merged and a<=merged[-1][1]:merged[-1][1]=max(merged[-1][1],b)
    else:merged.append([a,b])
print("query-range union",sum(b-a for a,b in merged),len(merged),flush=True)
data=p/"BayesDel_170824_noAF.GRCh37.gz"
size=549233261
if not data.exists():
    tmp=p/"whole-reference.part"
    chunks=[(a,min(a+8*1024**2,size)-1) for a in range(0,size,8*1024**2)]
    def get(r):
        for attempt in range(3):
            try:return fetch("GRCh37",*r)
            except Exception:
                if attempt==2:raise
    with tmp.open("wb") as f, cf.ThreadPoolExecutor(4) as ex:
        for buf in ex.map(get,chunks):f.write(buf)
    assert tmp.stat().st_size==size
    subprocess.run(["bgzip","-t",str(tmp)],check=True)
    tmp.rename(data)
shutil.copyfile(p/"GRCh37.tbi",p/(data.name+".tbi"))
sites=sorted({(c,pos) for c,pos,_,_ in keys},key=allele_sort)
bed=p/"positions.bed";bed.write_text("".join("%s\t%d\t%d\n"%(c,pos-1,pos) for c,pos in sites))
lookup={}
with subprocess.Popen(["tabix","-R",str(bed),str(data)],stdout=subprocess.PIPE,text=True) as proc:
    for line in proc.stdout:
        c,pos,ref,alt,v=line.rstrip("\n").split("\t");k=c,int(pos),ref,alt
        if k in keys:
            assert k not in lookup or lookup[k]==v
            lookup[k]=v
    assert proc.wait()==0
labels=collections.Counter();errors=[];numbers=collections.Counter()
with (p/"author-comparison.tsv").open("w") as f:
    f.write("chrom\tpos\tref\talt\tstudy_scores\tauthor_score\tstatus\tmax_absolute_difference\n")
    for k,raw in keys.items():
        v=lookup.get(k);label,d=classify(raw,v);labels[label]+=1;numbers[len(scores(raw))]+=1
        if d is not None:errors.append(d)
        f.write("\t".join(map(str,[*k,raw,v or "",label,"" if d is None else d]))+"\n")
gz=p/"GRCh37-noAF.study-keys.tsv.gz"
with gz.open("wb") as f:
    source=("#Chr\tStart\tref\talt\tBayesDel_nsfp33a_noAF\n"+"".join("\t".join(map(str,[*k,lookup[k]]))+"\n" for k in sorted(lookup,key=allele_sort))).encode()
    subprocess.run(["bgzip","-c"],input=source,stdout=f,check=True)
subprocess.run(["tabix","-f","-s","1","-b","2","-e","2",str(gz)],check=True)
report=dict(status="completed",study="P103, published Supplementary Table 5",primary_build="GRCh37, as stated for the de novo cohort annotations",
    study_input_sha256=sha(study),distinct_keys=len(keys),distinct_positions=len(sites),chromosomes=sorted(set(k[0] for k in keys)),
    build_check=dict(sampled_alleles=len(sub),selection="2nd, 50th and 98th percentile by within-chromosome coordinates among study-scored alleles",results=build_summary),
    primary_author_source=dict(file_id="1WCXmNoGO6-tVZF1pqXYxcE1YFlS9rDR4",bytes=size,sha256=sha(data),index_sha256=sha(p/"GRCh37.tbi"),
       estimated_bounded_range_union_bytes=sum(b-a for a,b in merged),nonoverlapping_range_requests=len(merged)),
    score_tolerance=1e-6,reported_scores_per_key=numbers,classification=labels,matched_source_scores=len(lookup),maximum_absolute_difference=max(errors,default=None),
    same_at_1e_12=sum(e<=1e-12 for e in errors),same_at_1e_8=sum(e<=1e-8 for e in errors),
    source_subset_sha256=sha(gz),comparison_tsv_sha256=sha(p/"author-comparison.tsv"))
(root/"ORIGINAL-P103.json").write_text(json.dumps(report,indent=2)+"\n")
