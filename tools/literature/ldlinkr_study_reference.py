"""Fetch indexed GRCh37 Phase 3 VCF records at the published study coordinates.

This saves original public VCF records, including overlapping alternate records at
a candidate coordinate. A separate comparison verifies the variant identities.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


BASE = "https://1000genomes.s3.amazonaws.com/release/20130502/"
FILENAME = "ALL.chr{}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"


def records(args):
    wanted = defaultdict(set)
    for path in args.rows:
        with path.open() as f:
            for r in csv.DictReader(f,delimiter="\t"):
                c, pos = int(r["chrom"]),int(r["pos"])
                wanted[c].add(pos)
                if r["query_pos"]:
                    wanted[c].add(int(r["query_pos"]))
                if r["proxy"] == ".":
                    wanted[c].add(pos-1)
    args.work.mkdir(parents=True,exist_ok=True)
    def fetch(entry):
        chrom, positions = entry
        regions = args.work/f"chr{chrom}.regions.tsv"
        regions.write_text("".join(f"{chrom}\t{pos}\t{pos}\n" for pos in sorted(positions)))
        source=BASE+FILENAME.format(chrom)
        cmd=["tabix", "-h", "-R", str(regions.resolve()), source]
        out = args.work/f"chr{chrom}.vcf"
        if not out.exists():
            tmp=out.with_suffix(".incomplete")
            with subprocess.Popen(cmd,cwd=args.work,stdout=subprocess.PIPE) as proc, tmp.open("wb") as dest:
                for line in proc.stdout:
                    if line.startswith(b"#"):
                        dest.write(line)
                    elif int(line.split(b"\t",2)[1]) in positions:
                        dest.write(line)
                if proc.wait():
                    raise RuntimeError("tabix failed retrieving chromosome "+str(chrom))
            tmp.replace(out)
        return chrom,source,out
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        groups=sorted(pool.map(fetch,sorted(wanted.items())))
    headers = None
    observed = {}
    with args.out.open("xb") as storage, gzip.GzipFile(filename="",fileobj=storage,mode="wb",mtime=0,compresslevel=4) as stream:
        for chrom,source,f in groups:
            lines=variants=0
            seen=set()
            header_seen=False
            with f.open("rb") as handle:
                for line in handle:
                    if line.startswith(b"##"):
                        if chrom==groups[0][0]:
                            stream.write(line)
                    elif line.startswith(b"#CHROM"):
                        if headers is None:
                            headers=line;stream.write(line)
                        elif line!=headers:
                            raise ValueError("Chromosome sample rosters differ")
                        header_seen=True
                    else:
                        c,pos,_,ref,alt=line.split(b"\t",5)[:5]
                        if int(c)!=chrom or int(pos) not in wanted[chrom]:
                            raise ValueError("Reference variant outside requested positions")
                        # tabix can emit an overlapping VCF record more than once across queried ranges.
                        identity=(pos,ref,alt,line.split(b"\t",4)[2])
                        if identity in seen:
                            continue
                        seen.add(identity);stream.write(line);variants+=1
                    lines+=1
            if not header_seen or not variants:
                raise ValueError("No reference data returned for chromosome "+str(chrom))
            observed[str(chrom)]={"url":source,"requested_positions":len(wanted[chrom]),"source_records":variants}
    if len(headers.rstrip(b"\n").split(b"\t"))-9!=2504:
        raise ValueError("Expected the 2,504 Phase 3 participants")
    return {"build":"GRCh37","source_release":"20130502, phase3_shapeit2_mvncall_integrated_v5a",
            "sample_count":2504,"chromosomes":observed,"compressed_bytes":args.out.stat().st_size,
            "compressed_sha256":hashlib.sha256(args.out.read_bytes()).hexdigest()}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows",type=Path,nargs="+",required=True)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    if not 1<=args.workers<=8:
        parser.error("select 1 to 8 indexed-read workers")
    meta=records(args)
    args.out.with_suffix(".sources.json").write_text(json.dumps(meta,indent=2)+"\n")
