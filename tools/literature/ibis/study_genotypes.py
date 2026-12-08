"""Prepare private, study-linked chromosome 3 PLINK controls from released diploid data.

The published Hazelton example includes imputed diploid genotype and probability records.
The AADR negative cohort requires the original supplement participant list and the public
Poseidon janno tables on the host. The two public maps record genetic positions in Morgans.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import re
import subprocess
import tempfile
import zipfile
from pathlib import Path

def encode(calls):
    out = bytearray((len(calls) + 3) // 4)
    for i, x in enumerate(calls):
        out[i // 4] |= x << (2 * (i % 4))
    return out

class Panel:
    def __init__(self, path, samples):
        self.path = path
        self.samples = samples
        self.bed = path.with_suffix(".bed").open("xb")
        self.bim = path.with_suffix(".bim").open("x")
        self.bed.write(bytes((108, 27, 1)))
        path.with_suffix(".fam").write_text("".join(f"0 {s} 0 0 0 -9\n" for s in samples))
        self.counts = collections.Counter()
        self.n = 0
        self.previous = (-1, -1)

    def add(self, bp, marker, cm, a1, a2, calls):
        assert bp > self.previous[0] and cm >= self.previous[1] and len(calls) == len(self.samples)
        self.previous = (bp, cm)
        self.bed.write(encode(calls))
        self.bim.write(f"3\t{marker}\t{cm:.12g}\t{bp}\t{a1}\t{a2}\n")
        self.counts.update(calls)
        self.n += 1

    def finish(self):
        self.bed.close()
        self.bim.close()
        assert self.path.with_suffix(".bed").stat().st_size == 3 + self.n * ((len(self.samples) + 3) // 4)
        return dict(samples=len(self.samples), markers=self.n, homozygous=self.counts[0]+self.counts[3],
                    heterozygous=self.counts[2], missing=self.counts[1])

def hazelton(root):
    positions = {int(row.split()[1]) for row in (root/"snps_bcftools_ch3.csv").open()}
    mapping = {}
    for row in (root/"v51.1_1240k.snp").open():
        marker, chrom, morgans, bp, a1, a2 = row.split()
        if chrom == "3" and int(bp) in positions:
            assert int(bp) not in mapping
            mapping[int(bp)] = (marker, float(morgans) * 100, {a1,a2})
    counters = collections.Counter()
    with gzip.open(root/"example_hazelton_chr3.vcf.gz","rt") as src:
        for line in src:
            if line.startswith("##"):
                continue
            cols = line.rstrip().split("\t")
            if line.startswith("#CHROM"):
                samples = cols[9:]
                panels = {n:Panel(root/n,samples) for n in ["hazelton-gt","hazelton-gp99"]}
                continue
            counters["vcf_records"] += 1
            bp = int(cols[1])
            if bp not in mapping or len(cols[3]) != 1 or len(cols[4]) != 1 or cols[6] not in {".","PASS"}:
                continue
            marker, cm, alleles = mapping[bp]
            if {cols[3],cols[4]} != alleles:
                counters["excluded_allele_mismatch"] += 1
                continue
            fmt = cols[8].split(":")
            gt, gp = fmt.index("GT"), fmt.index("GP")
            hard, confident = [], []
            for val in cols[9:]:
                fields = val.split(":")
                alleles = re.split(r"[|/]", fields[gt])
                call = 1 if "." in alleles else (0,2,3)[sum(map(int,alleles))]
                hard.append(call)
                probs = fields[gp].split(",")
                confident.append(call if all(x!="." for x in probs) and max(map(float,probs))>0.99 else 1)
            for name,calls in [("hazelton-gt",hard),("hazelton-gp99",confident)]:
                panels[name].add(bp,marker,cm,cols[3],cols[4],calls)
    return dict(eligible_positions=len(positions), mapped=len(mapping), **counters, panels={k:p.finish() for k,p in panels.items()})

def aadr(root, selected):
    objects = json.loads((root/"AADR-REFERENCES.json").read_text())["objects"]
    selected = [x for x in selected if x["Genotype_Ploidy"]=="diploid"]
    packages = sorted({x["package"] for x in selected})
    shard_samples, bases = {}, []
    nrows = 0
    for i, line in enumerate((root/"1240K-shared.bim").open()):
        chrom, marker, morgans, bp, a1, a2 = line.split()
        if chrom == "3":
            bases.append((i,int(bp),marker,100*float(morgans),a1,a2))
        nrows += 1
    indices = [b[0] for b in bases]
    assert list(range(min(indices),max(indices)+1)) == indices
    shard_data, ids = [], []
    for package in packages:
        target = [x["Poseidon_ID"] for x in selected if x["package"]==package]
        # Both curated janno metadata and FAM use the Poseidon ID.
        all_samples=[l.split()[1] for l in (root/(package+".fam")).open()]
        assert len(set(all_samples))==len(all_samples)
        stride=(len(all_samples)+3)//4
        ref=next(r for r in objects if r["package"]==package and r["uri"].endswith(".bed"))
        assert ref["bytes"]==3+stride*nrows and ref["full_generation_readback_verified"]
        uri=ref["uri"]+"#"+str(ref["generation"])
        lo,hi=3+stride*min(indices),3+stride*(max(indices)+1)-1
        # Download only the chromosome 3 byte range. Genotype bytes remain on the private host.
        with tempfile.TemporaryFile() as fh:
            subprocess.run(["gcloud","storage","cat","--range",f"{lo}-{hi}",uri],stdout=fh,check=True)
            assert fh.tell()==hi-lo+1
            fh.seek(0)
            slab=fh.read()
        ix=[all_samples.index(x) for x in target]
        shard_data.append((stride,slab,ix))
        ids.extend(target)
    out=Panel(root/"negative-diploid",ids)
    for j,(_,bp,marker,cm,a1,a2) in enumerate(bases):
        calls=[]
        for stride,slab,ix in shard_data:
            for i in ix:
                calls.append((slab[j*stride+i//4]>>(2*(i%4)))&3)
        out.add(bp,marker,cm,a1,a2,calls)
    return out.finish()

def references(root, panels):
    """Extract the independent ancIBD call set for the Hazelton panel, preserving source Morgans privately."""
    pairdata = {}
    with zipfile.ZipFile(next(root.glob("ibd220*.tsv.zip"))) as z:
        member=next(x for x in z.namelist() if "/" not in x and x.endswith(".tsv"))
        import io
        with z.open(member) as f:
            for n in panels:
                ids=[l.split()[1] for l in (root/(n+".fam")).open()]
                pairdata[n]=({s.split(".")[0]:s for s in ids},[])
            for row in csv.DictReader(io.TextIOWrapper(f),delimiter="\t"):
                if int(row["ch"])!=3:continue
                for key,(names,calls) in pairdata.items():
                    a,b=row["iid1"].split(".")[0],row["iid2"].split(".")[0]
                    if a in names and b in names and a!=b:
                        calls.append((names[a],names[b],3,100*float(row["StartM"]),100*float(row["EndM"])))
    result={}
    for n,(_,calls) in pairdata.items():
        with (root/(n+".ancibd.tsv")).open("x") as f:
            f.write("iid1\tiid2\tchrom\tstart_cm\tend_cm\n")
            csv.writer(f,delimiter="\t",lineterminator="\n").writerows(calls)
        result[n]=dict(segments=len(calls),pairs_with_calls=len({tuple(sorted(x[:2])) for x in calls}),
                       max_cm=max((x[4]-x[3] for x in calls),default=None))
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--negative-ids",type=Path,help="Private one-ID-per-line list from P078 Supplementary Note 7.")
    p.add_argument("--stage",choices=["hazelton","aadr","references"],required=True)
    a=p.parse_args()
    if a.stage=="hazelton":
        result=hazelton(a.root)
    elif a.stage=="aadr":
        ids=set(a.negative_ids.read_text().split())
        assert len(ids)==13
        selected=json.loads((a.root/"selected-aadr-meta.json").read_text())
        result=aadr(a.root,[r for r in selected if r["Poseidon_ID"].split(".")[0] in ids])
    else:
        result=references(a.root,["hazelton-gt","negative-diploid"])
    (a.root/("prepared-"+a.stage+".json")).write_text(json.dumps(result,indent=2)+"\n")
