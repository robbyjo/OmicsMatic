"""Build ancestry-specific 1000 Genomes Phase 3 panels for measured Pan-UKB MCHC hits."""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import json
import shutil
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

POPS = ("EAS", "AFR", "AMR", "EUR")
BUCKET = "https://1000genomes.s3.amazonaws.com/"
RELEASE = "release/20130502/"
SAMPLES = "integrated_call_samples_v3.20130502.ALL.panel"

def digest(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()

def prepare(hits, out):
    groups = {}
    counts = dict(significant_union=0, non_autosomal=0, incomplete_p=0,
                  low_confidence_or_missing_effect=0, high_confidence_autosomal=0)
    with hits.open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            counts["significant_union"] += 1
            chrom = row["chr"]
            if not chrom.isdigit() or not 1 <= int(chrom) <= 22:
                counts["non_autosomal"] += 1
                continue
            if any(row["neglog10_pval_"+p] == "NA" for p in POPS):
                counts["incomplete_p"] += 1
                continue
            if any(row["low_confidence_"+p] != "false" or row["beta_"+p] == "NA" or
                   row["se_"+p] == "NA" or float(row["se_"+p]) <= 0 for p in POPS):
                counts["low_confidence_or_missing_effect"] += 1
                continue
            key = ":".join(row[k] for k in ("chr","pos","ref","alt"))
            group = groups.setdefault(int(chrom), {})
            if key in group: raise ValueError("Duplicate GWAS variant "+key)
            group[key] = row
            counts["high_confidence_autosomal"] += 1
    with (out/"selection.tsv").open("x") as f:
        print("chrom","pos","snp",*POPS,sep="\t",file=f)
        for chrom,h in sorted(groups.items()):
            for key,row in sorted(h.items(),key=lambda item:(int(item[1]["pos"]),item[0])):
                print(chrom,row["pos"],key,*(row["neglog10_pval_"+p] for p in POPS),sep="\t",file=f)
    return groups,counts

def intervals(positions):
    start = end = None
    for pos in sorted(set(positions)):
        if end is None or pos-end > 100000:
            if start is not None: yield start,end
            start = pos
        end = pos
    if start is not None: yield start,end

def write_chrom(chrom, hits, out):
    folder = out/str(chrom)
    folder.mkdir()
    endpoint = BUCKET + "?list-type=2&prefix=" + RELEASE + f"ALL.chr{chrom}.phase3"
    with urllib.request.urlopen(endpoint,timeout=40) as f: listing = ET.fromstring(f.read())
    keys = [n.text for n in listing.iter() if n.tag.endswith("}Key") and n.text.endswith(".genotypes.vcf.gz")]
    if len(keys) != 1: raise ValueError(f"Unexpected release list for chromosome {chrom}: {keys}")
    url = BUCKET + keys[0]
    def head(target):
        with urllib.request.urlopen(urllib.request.Request(target,method="HEAD"),timeout=40) as r:
            return {"url":target,"etag":r.headers["ETag"],"bytes":int(r.headers["Content-Length"])}
    release = head(url)
    release["index"] = head(url+".tbi")
    regions = list(intervals(int(r["pos"]) for r in hits.values()))
    with (folder/"regions.tsv").open("x") as f:
        for a,b in regions: print(chrom,a,b,sep="\t",file=f)
    samples = subprocess.check_output(["bcftools","query","-l",url],cwd=folder,text=True).splitlines()
    with (folder/"samples.txt").open("x") as f: print(*samples,sep="\n",file=f)
    output = folder/"selected.vcf.gz"
    seen = set()
    cmd = ["bcftools","query","-R","regions.tsv","-f","%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n",url]
    with output.open("xb") as binary, gzip.GzipFile(fileobj=binary,mode="wb",compresslevel=3,mtime=0) as g:
        with subprocess.Popen(cmd,stdout=subprocess.PIPE,cwd=folder) as proc:
            for line in proc.stdout:
                fields = line.rstrip(b"\n").split(b"\t",4)
                key = b":".join(fields[:4]).decode()
                if key not in hits: continue
                if key in seen: raise ValueError("Duplicate reference variant "+key)
                seen.add(key)
                c,p,ref,alt,gt = fields
                g.write(b"\t".join((c,p,key.encode(),ref,alt,b".",b"PASS",b".",b"GT",gt))+b"\n")
            if proc.wait() != 0: raise RuntimeError("bcftools query failed on "+str(chrom))
    release.update(regions=len(regions), candidates=len(hits), matched=len(seen), subset_sha256=digest(output))
    (folder/"receipt.json").write_text(json.dumps(release,indent=2)+"\n")
    return chrom,release

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("hits",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--jobs",type=int,default=4)
    args = ap.parse_args()
    out = args.out.resolve()
    out.mkdir()
    groups,counts = prepare(args.hits,out)
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as ex:
        futures = [ex.submit(write_chrom,c,h,out) for c,h in sorted(groups.items())]
        records = dict(task.result() for task in futures)
    samples = None
    vcf = out/"panel.vcf.gz"
    with vcf.open("xb") as raw, gzip.GzipFile(fileobj=raw,mode="wb",mtime=0,compresslevel=3) as g:
        for chrom in sorted(groups):
            folder = out/str(chrom)
            ids = (folder/"samples.txt").read_text().splitlines()
            if samples is None:
                samples = ids
                g.write(b"##fileformat=VCFv4.2\n")
                for c in sorted(groups): g.write(f"##contig=<ID={c}>\n".encode())
                g.write(b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
                g.write(("\t".join(["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids])+"\n").encode())
            if samples != ids: raise ValueError("Population panel sample order changed")
            with gzip.open(folder/"selected.vcf.gz","rb") as f: shutil.copyfileobj(f,g)
    with urllib.request.urlopen(BUCKET+RELEASE+SAMPLES,timeout=60) as source:
        (out/SAMPLES).write_bytes(source.read())
    with (out/SAMPLES).open() as f: membership = {r["sample"]:r["super_pop"] for r in csv.DictReader(f,delimiter="\t")}
    if set(samples) != set(membership): raise ValueError("Sample annotation disagrees with VCF")
    panel_counts = {}
    for pop in POPS:
        ids = [s for s in samples if membership[s] == pop]
        keep = out/(pop+".keep")
        keep.write_text("".join(name+" "+name+"\n" for name in ids))
        subprocess.run(["plink2","--threads","2","--vcf",str(vcf),"--double-id","--keep",str(keep),
                        "--make-bed","--out",str(out/pop)],check=True)
        panel_counts[pop] = {"samples":len(ids),"files":{e:digest(out/(pop+"."+e)) for e in ["bed","bim","fam"]}}
    receipt = {"gwas_selection":counts,"chromosomes":records,"reference_populations":panel_counts,
               "selection_sha256":digest(out/"selection.tsv"),"input_hits_sha256":digest(args.hits),
               "sample_annotation":{"url":BUCKET+RELEASE+SAMPLES,"sha256":digest(out/SAMPLES)},
               "tools":{"bcftools":subprocess.check_output(["bcftools","--version"],text=True).splitlines()[0],
                        "plink2":subprocess.check_output(["plink2","--version"],text=True).strip()}}
    (out/"panel.json").write_text(json.dumps(receipt,indent=2)+"\n")

if __name__ == "__main__":
    main()
