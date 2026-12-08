"""Project PASS 10x deletion breakpoints into historical DELLY site-genotyping input."""
import argparse
import csv
import gzip
import subprocess
from pathlib import Path

from native_panel import WINDOWS

def project(sources, reference, out):
    def covered(pos):
        return any(start <= pos <= stop for start, stop in WINDOWS)
    sites = {}
    exclusions = []
    for path in sources:
        with gzip.open(path, "rt") as stream:
            for line in stream:
                if line.startswith("#"):
                    continue
                chrom, position, variant, ref, alt, _, filt, annotation = line.split("\t")[:8]
                if chrom != "chr21" or filt != "PASS" or alt != "<DEL>":
                    continue
                info = dict(term.split("=", 1) for term in annotation.split(";") if "=" in term)
                start, end = int(position), int(info["END"])
                if not (covered(start) and covered(end)):
                    continue
                if info["SVTYPE"] != "DEL" or end <= start:
                    raise ValueError(variant)
                source = f"{path.name}:{variant}"
                if (start, end) in sites:
                    sites[start, end][1].append(source)
                else:
                    seq = subprocess.check_output(["samtools","faidx",str(reference),f"chr21:{start}-{start}"],text=True).splitlines()[1]
                    if seq.upper() != ref.upper():
                        exclusions.append([source, start, end, ref, seq.upper()])
                        continue
                    sites[start, end] = (ref.upper(), [source])
    with (out/"producer-site-exclusions.tsv").open("w") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["source", "pos", "end", "producer_ref", "benchmark_ref"])
        writer.writerows(exclusions)
    if not sites:
        raise ValueError("No source deletions with both breakpoints inside the benchmark")
    header = ['##fileformat=VCFv4.2','##contig=<ID=chr21,length=48129895>',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="Source 10x deletion end">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Source structural variant class">',
        '##INFO=<ID=CT,Number=1,Type=String,Description="Canonical deletion orientation for supplied sites">',
        '##ALT=<ID=DEL,Description="Deletion">',
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
    with (out/"producer-sites.vcf").open("w") as v, (out/"producer-site-roles.tsv").open("w") as table:
        v.write("\n".join(header)+"\n")
        writer = csv.writer(table,delimiter="\t",lineterminator="\n")
        writer.writerow(["chrom","pos","end","input_id","source_records"])
        for i, ((start,end), (ref, rows)) in enumerate(sorted(sites.items())):
            name = f"tenx_{i}"
            writer.writerow(["chr21",start,end,name,",".join(rows)])
            v.write(f"chr21\t{start}\t{name}\t{ref}\t<DEL>\t.\tPASS\tSVTYPE=DEL;END={end};CT=3to5\n")
    subprocess.run(["bcftools","view","-Ob","-o",str(out/"producer-sites.bcf"),str(out/"producer-sites.vcf")],check=True)
    subprocess.run(["bcftools","index","-f",str(out/"producer-sites.bcf")],check=True)
    print(f"Projected {len(sites)} source-defined deletions; no mapping qualities supplied.")
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("sources",type=Path,nargs="+")
    args = parser.parse_args()
    project(args.sources,args.reference,args.out)
