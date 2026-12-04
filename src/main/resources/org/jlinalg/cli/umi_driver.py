"""Run and validate the original UMI-tools 1.0.1 operations requested by the Java entry point."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys

# Start the pinned interpreter with a known hash seed for reproducible tied representatives.
if __name__ == "__main__" and sys.flags.isolated:
    env = dict(os.environ, PYTHONHASHSEED="0")
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    os.execve(sys.executable, [sys.executable, "-s", __file__, *sys.argv[1:]], env)

try:
    import numpy
    import pysam
    import umi_tools
    from umi_tools.network import UMIClusterer
    if umi_tools.__version__ != "1.0.1":
        raise ImportError("Expected UMI-tools 1.0.1, found "+umi_tools.__version__)
except (ImportError, OSError, ValueError) as exc:
    Path("runtime-unavailable.txt").write_text(str(exc))
    raise


def collapse(args):
    counts = {}
    with args.input.open() as f:
        reader = csv.reader(f, delimiter="\t")
        if next(reader, None) != ["barcode", "count"]:
            raise ValueError("Require barcode and count TSV columns")
        for barcode, value in reader:
            key = barcode.encode("ascii")
            n = int(value)
            if n <= 0 or key in counts or not re.fullmatch(b"[ACGTN]+", key):
                raise ValueError("Require distinct A/C/G/T/N barcodes with positive counts")
            counts[key] = n
    if len({len(k) for k in counts}) != 1:
        raise ValueError("Supply nonempty equal-length barcodes")
    originals = UMIClusterer(cluster_method=args.network)(counts, args.distance)
    seen = set()
    with open("groups.tsv", "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["barcode","count","representative","group_count","tied_maxima"])
        for group in originals:
            lead = group[0]
            weight = sum(counts[k] for k in group)
            ties = sum(counts[k] == counts[lead] for k in group)
            for k in group:
                if k in seen or counts[k] > counts[lead]:
                    raise ValueError("Upstream grouping repeated a barcode or returned an invalid representative")
                seen.add(k)
                writer.writerow([k.decode(),counts[k],lead.decode(),weight,ties])
    if seen != set(counts):
        raise ValueError("Upstream omitted input barcodes")
    return dict(input_barcodes=len(counts), groups=len(originals))


def alignments(args, warnings):
    if args.method=="count" and not args.gene_tag:
        raise ValueError("count requires --gene-tag from a gene-annotated BAM")
    if args.cell_tag and (args.per_cell!="true" or args.umi_source!="tag"):
        raise ValueError("--cell-tag requires --per-cell true and --umi-source tag")
    if args.umi_tag and args.umi_source!="tag":
        raise ValueError("--umi-tag requires --umi-source tag")
    if args.umi_source=="tag" and not args.umi_tag:
        raise ValueError("Specify the actual --umi-tag from this BAM")
    if args.umi_separator and args.umi_source!="read_id":
        raise ValueError("--umi-separator applies to read_id UMIs")
    tags=[t for t in (args.umi_tag,args.cell_tag,args.gene_tag,args.assigned_tag) if t]
    if any(not re.fullmatch("[A-Za-z][A-Za-z0-9]",t) for t in tags):
        raise ValueError("Require two-character SAM tags")
    with pysam.AlignmentFile(str(args.input),"rb") as bam:
        bam.check_index()
        if bam.header.get("HD",{}).get("SO") not in (None,"coordinate"):
            raise ValueError("Coordinate-sort and index the BAM")
        reads = mapped = inspected = missing = no_separator = 0
        for r in bam.fetch(until_eof=True):
            reads += 1
            if r.is_unmapped: continue
            mapped += 1
            if args.paired=="true" and r.is_read2: continue
            inspected += 1
            if args.umi_tag and not r.has_tag(args.umi_tag): missing += 1
            if args.umi_source=="read_id" and (args.umi_separator or "_") not in r.query_name: no_separator += 1
    if no_separator:
        raise ValueError(f"{no_separator} mapped read names have no requested UMI separator. Check --umi-source and the BAM tags.")
    if missing:
        warnings.append(f"{missing} of {inspected} mapped records inspected for UMIs lacked {args.umi_tag}. Examine the source BAM and the upstream log for skipped records.")
    if inspected and missing==inspected:
        raise ValueError("All mapped records lack the requested UMI tag. Correct --umi-tag or --umi-source.")
    output = "deduplicated.bam" if args.method=="dedup" else "counts.tsv"
    argv=[sys.executable,"-s","-m","umi_tools.umi_tools",args.method,"--stdin="+str(args.input),"--stdout="+output,
          "--log=umi-tools.log","--random-seed="+str(args.seed),"--method="+args.network,
          "--edit-distance-threshold="+str(args.distance),"--extract-umi-method="+args.umi_source]
    for key,value in [("umi-tag",args.umi_tag),("umi-separator",args.umi_separator),("gene-tag",args.gene_tag),
                      ("assigned-status-tag",args.assigned_tag),("skip-tags-regex",args.skip_tags_regex),("cell-tag",args.cell_tag)]:
        if value is not None: argv.append("--"+key+"="+value)
    for name in ["unpaired_reads","chimeric_pairs","unmapped_reads"]:
        value=getattr(args,name)
        if value is not None:
            if args.paired!="true": raise ValueError("Pair-handling policies require --paired true")
            argv.append("--"+name.replace("_","-")+"="+value)
    if args.paired=="true": argv.append("--paired")
    if args.per_cell=="true": argv.append("--per-cell")
    env=dict(os.environ, PYTHONHASHSEED="0")
    env.pop("PYTHONPATH",None);env.pop("PYTHONHOME",None)
    subprocess.run(argv,check=True,env=env)
    with open("umi-tools.log") as log:
        warnings.extend(dict.fromkeys(line.split(" WARNING ",1)[1].strip() for line in log if " WARNING " in line))
    mate_counts={}
    if args.method=="dedup":
        output_count=first=second=0
        with pysam.AlignmentFile(output,"rb") as out:
            for record in out.fetch(until_eof=True):
                output_count+=1
                first+=int(record.is_read1)
                second+=int(record.is_read2)
        if args.paired=="true":
            mate_counts=dict(first_mate_records=first,second_mate_records=second,other_records=output_count-first-second)
            if first!=second:
                warnings.append(f"Output contains {first} first mates and {second} second mates. Inspect mate availability and choose the appropriate unpaired, chimeric and unmapped policies before interpreting pair counts.")
        if output_count>reads: raise ValueError("Deduplicated BAM has more alignment records than the input")
    else:
        with open(output) as out:
            reader=csv.DictReader(out,delimiter="\t")
            expected=["gene","cell","count"] if args.per_cell=="true" else ["gene","count"]
            if reader.fieldnames!=expected: raise ValueError("Unexpected count columns: "+str(reader.fieldnames))
            output_count=0
            for row in reader:
                n=int(row["count"])
                if n<0 or not row["gene"]: raise ValueError("Invalid upstream count row")
                output_count+=n
    if not output_count:
        warnings.append("The upstream output is empty. Inspect gene assignments, UMI encoding, mapped reads and filters before downstream analysis.")
    return dict(input_records=reads,mapped_records=mapped,missing_umi_tag=missing,output_records_or_molecules=output_count,
                argv=argv[4:],python_hash_seed=0,output_mates=mate_counts,umi_records_inspected=inspected)


def main():
    p=argparse.ArgumentParser()
    p.add_argument("method",choices=["collapse","dedup","count"])
    p.add_argument("input",type=Path)
    p.add_argument("network",choices=["unique","percentile","cluster","directional","adjacency"])
    p.add_argument("distance",type=int)
    p.add_argument("--umi-source",choices=["read_id","tag","umis"],default="read_id")
    for option in ["umi-tag","umi-separator","gene-tag","cell-tag","assigned-tag","skip-tags-regex"]:
        p.add_argument("--"+option)
    for option in ["unpaired-reads","chimeric-pairs","unmapped-reads"]:
        p.add_argument("--"+option,choices=["use","discard"])
    for option in ["paired","per-cell"]:
        p.add_argument("--"+option,choices=["true","false"],default="false")
    p.add_argument("--seed",type=int,default=1)
    args=p.parse_args()
    if args.distance<0 or not 1<=args.seed<=4294967295:
        raise ValueError("Require nonnegative distance and seed 1..4294967295")
    if args.method=="collapse" and args.network not in {"cluster","directional","adjacency"}:
        raise ValueError("Select cluster, directional or adjacency for barcodes")
    warnings=[]
    result=collapse(args) if args.method=="collapse" else alignments(args,warnings)
    result.update(version=umi_tools.__version__,python=sys.version,numpy=numpy.__version__,pysam=pysam.__version__,
                  network=args.network,distance=args.distance)
    Path("summary.json").write_text(json.dumps(result,indent=2)+"\n")
    if warnings: Path("WARNINGS.md").write_text("# UMI-tools findings\n\n"+"\n".join(warnings)+"\n")


if __name__=="__main__":
    main()
