"""Prepare two independent healthy cell groups and intact GRCh38 chromosome 21 from GSE186458."""
import argparse,csv,gzip,hashlib,json,re,urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

FASTA="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
GROUPS={"Bcell":("GSM5652316","GSM5652317","GSM5652318"),"Mono":("GSM5652302","GSM5652303","GSM5652304")}
def dg(data):return hashlib.sha256(data).hexdigest()

def reference(root):
    refs=root/"refs"
    assert dg((refs/"atlas-blocks.hg38.bed.gz").read_bytes())=="6a5bfb3ee00c9a8b57785bbd7beaf015cc4ad1a6822820a208e2f04e1d3e1aff"
    source="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr21.fa.gz"
    path=refs/"chr21.fa.gz"
    if not path.is_file():
        with urllib.request.urlopen(source,timeout=150) as r:path.write_bytes(r.read())
    with gzip.open(path,"rb") as f:
        assert f.readline().strip()==b">chr21"
        sequence=b"".join(f.read().split()).upper()
    size=len(sequence)
    positions=[m.start() for m in re.finditer(b"CG",sequence)]
    blocks=count=0; first_index=None
    with gzip.open(refs/"atlas-blocks.hg38.bed.gz","rt") as handle:
        for line in handle:
            if not line.startswith("chr21\t"):
                if blocks:break
                continue
            a,b,start,stop=map(int,line.split()[1:5])
            if first_index is None:
                first_index=start; first_p=positions.index(a-1)
            assert start==first_index+count
            assert positions[first_p+start-first_index]==a-1 and positions[first_p+stop-1-first_index]==b-2
            count+=stop-start;blocks+=1
    assert first_p==0 and count==len(positions)==462299 and blocks==122948
    covered=positions[first_p:first_p+count]
    target=refs/"chr21-grch38-cpg-index.tsv.gz"
    with target.open("wb") as binary,gzip.GzipFile(fileobj=binary,filename="",mode="wb",mtime=0) as g:
        g.write(b"chrom\tstart\tcpg_index_1based\n")
        for i,p in enumerate(covered,first_index):g.write(f"chr21\t{p}\t{i}\n".encode())
    return dict(full_reference_CpGs=len(positions),indexed_CpGs=count,unindexed_leading=first_p,
                unindexed_trailing=len(positions)-first_p-count,cpg_index_first=first_index,cpg_index_last=first_index+count-1,
                genomic_bases=size,sequence_sha256=dg(sequence),index_sha256=dg(target.read_bytes()),atlas_chr21_blocks=blocks,
                block_boundaries_checked=2*blocks,fasta=source,compressed_sha256=dg(path.read_bytes()),genome="GRCh38")

def geo_samples(soft):
    samples={};current=None
    for line in gzip.open(soft,"rt"):
        if line.startswith("^SAMPLE = "):
            current=line.rstrip().split(" = ")[1];samples[current]={}
        if not current or not line.startswith("!Sample_"):continue
        key,_,v=line.rstrip().partition(" = ")
        samples[current].setdefault(key[8:],[]).append(v)
    found={}
    for group,expected in GROUPS.items():
        label="Blood-B-" if group=="Bcell" else "Blood-Monocytes-"
        accessions=[x for x,v in samples.items() if any(re.search(re.escape(label)+r"Z[A-Za-z0-9]+(?:$|[ ._])",s) for s in v.get("title",[]))]
        assert set(accessions)==set(expected),(group,accessions)
        for a in expected:
            urls=[s.replace("ftp://","https://") for key,values in samples[a].items() if key.startswith("supplementary_file") for s in values if s.endswith(".hg38.beta")]
            assert len(urls)==1 and urls[0].startswith(f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5652nnn/{a}/suppl/{a}_")
            found[a]=urls[0]
    return found

def matrix(root):
    refs=root/"refs"
    assert dg((refs/"regional-cpg-index.tsv").read_bytes())=="d7d6b80f61ae7df7674026386ed40093cea55d09167153d3c4cdf2958b188583"
    assert dg((refs/"S8-region-statistics.tsv").read_bytes())=="df205af3bb47f8f1a93c32858c5b22ef55f4807dbf35150979eff58098fa246a"
    groups={sid:group for group,sids in GROUPS.items() for sid in sids}
    urls=geo_samples(refs/"GSE186458_family.soft.gz")
    with (refs/"S8-region-statistics.tsv").open() as f:regions=list(csv.DictReader(f,delimiter="\t"))
    coordinates=[(r["chromosome"],int(r["start"]),int(r["stop"])) for r in regions]
    def parse(f):return {(r["chrom"],int(r["start"]),int(r["cpg_index_1based"])) for r in csv.DictReader(f,delimiter="\t")}
    with (refs/"regional-cpg-index.tsv").open() as f:target=parse(f)
    with gzip.open(refs/"chr21-grch38-cpg-index.tsv.gz","rt") as f:chr21=parse(f)
    sites=sorted(target|chr21,key=lambda x:(x[0],x[1]))
    assert len({i for c,p,i in sites})==len(sites)
    order=list(groups)
    def fetch(sid):
        with urllib.request.urlopen(urls[sid],timeout=300) as r:data=r.read()
        assert len(data)==58803590
        called=bytearray()
        for c,p,i in sites:
            a=2*(i-1);m,n=data[a:a+2];assert m<=n;called.extend((m,n))
        return bytes(called),dict(accession=sid,group=groups[sid],source=urls[sid],bytes=len(data),sha256=dg(data),subset_bytes=len(called),subset_sha256=dg(called))
    with ThreadPoolExecutor(3) as pool:loaded=list(pool.map(fetch,order))
    for sid,(data,_) in zip(order,loaded):(root/(sid+".region-counts.bin")).write_bytes(data)
    literal={(c,p,i) for c,p,i in target if any(c==ch and s<=p<e for ch,s,e in coordinates)}
    ranges={"chr21":chr21,"S8":target}
    out={};stat={}
    for key in ranges:
        for depth in (5,31):
            k=(key,depth); f=(root/f"{key}-depth{depth}.tsv").open("w")
            f.write("chrom\tpos\t"+"\t".join(groups[sid]+"_"+sid for sid in order)+"\n")
            out[k]=f;stat[k]=0
    for j,site in enumerate(sites):
        counts=[(r[0][2*j],r[0][2*j+1]) for r in loaded];covered=[n for m,n in counts]
        if min(covered)<5 or max(covered)>=255:continue
        c,p,_=site;line=f"{c}\t{p+1}\t"+"\t".join(f"{m/n:.10f}" for m,n in counts)+"\n"
        for key,source in ranges.items():
            if site not in source:continue
            for depth in (5,31):
                if min(covered)>=depth:out[key,depth].write(line);stat[key,depth]+=1
    for f in out.values():f.close()
    for label,shift in [("as-bed",0),("one-based-inclusive",-1)]:
        with (root/f"S8-{label}.bed").open("w") as f:
            for ch,s,e in sorted(coordinates):f.write(f"{ch}\t{s+shift}\t{e}\n")
    return dict(samples=[v[1] for v in loaded],groups={k:list(v) for k,v in GROUPS.items()},
        candidate_chr21_sites=len(chr21),candidate_S8_literal=len(literal),candidate_S8_one_based_inclusive=len(target),
        measured_complete_sites={f"{k}-depth{d}":v for (k,d),v in stat.items()},region_count=len(coordinates),
        scope="All GEO samples with exact B or Monocytes classification. Memory B is a separate subtype. Positive unsaturated per-sample coverage >=5 or >=31 in each of six samples. Fractions are methylated/total counts. Positions count the forward C from one.")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("stage",choices=["reference","matrix"]);a=p.parse_args()
    data=reference(a.root) if a.stage=="reference" else matrix(a.root)
    (a.root/("STUDY-"+a.stage.upper()+".json")).write_text(json.dumps(dict(status="PASS",**data),indent=2)+"\n")
