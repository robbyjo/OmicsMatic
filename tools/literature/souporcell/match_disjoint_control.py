"""Split a completed public benchmark run into disjoint cells for an original cross-run scoring control."""
import argparse
from collections import Counter
from pathlib import Path
import shutil


def run(source, clusters_file, vcf, out):
    # Reuse one real input and its existing clustering. These are derived technical halves, not two study wells.
    out.mkdir(parents=True, exist_ok=False)
    halves = [out/"first", out/"second"]
    for half in halves:
        half.mkdir()
        name = "souporcell_merged_sorted_vcf.vcf.gz" if vcf.name.endswith(".gz") else "common_variants_covered.vcf"
        shutil.copyfile(vcf, half/name)
    clusters = clusters_file.read_text(encoding="utf-8").splitlines()
    labels = sorted({int(line.split()[2]) for line in clusters[1:] if line.split()[1] == "singlet"})
    if 0 not in labels or len(labels) < 2:
        raise ValueError("This technical control requires cluster 0 and at least two observed clusters.")
    reverse = dict(zip(labels,reversed(labels)))
    counters = Counter()
    selected = [[],[]]
    current = {}
    for old, line in enumerate(clusters[1:],1):
        fields = line.split()
        key = tuple(fields[1:3])
        side = counters[key] % 2
        counters[key] += 1
        if side == 1 and fields[1] == "singlet":
            fields[2] = str(reverse[int(fields[2])])
        selected[side].append("\t".join(fields))
        current[old] = (side,len(selected[side]))
    for i, half in enumerate(halves):
        (half/"clusters.tsv").write_text("\n".join([clusters[0],*selected[i]])+"\n",encoding="utf-8")
    for name in ("ref.mtx","alt.mtx"):
        with (source/name).open(encoding="utf-8") as inp:
            header, comment = inp.readline(), inp.readline()
            nrows, ncols, entries = map(int,inp.readline().split())
            if ncols != len(clusters)-1:
                raise ValueError("Cell calls and matrix dimensions differ")
            counts = [0,0]
            temp = [half/(name+".body") for half in halves]
            with temp[0].open("w",encoding="utf-8") as left, temp[1].open("w",encoding="utf-8") as right:
                handles = [left,right]
                for line in inp:
                    locus,old,val = line.split()
                    side,cell = current[int(old)]
                    handles[side].write(f"{locus} {cell} {val}\n")
                    counts[side] += 1
            if sum(counts) != entries:
                raise ValueError("Input matrix dimension line and record count differ")
        for i,half in enumerate(halves):
            with (half/name).open("w",encoding="utf-8") as output, temp[i].open(encoding="utf-8") as body:
                output.write(header+comment+f"{nrows} {len(selected[i])} {counts[i]}\n")
                shutil.copyfileobj(body,output)
            temp[i].unlink()


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--run",type=Path,required=True,help="Completed test run with clusters.tsv and paired ref.mtx and alt.mtx")
    cli.add_argument("--clusters",type=Path,help="Optional separate original clusters.tsv path")
    cli.add_argument("--vcf",type=Path,required=True,help="Original VCF in the exact row order of the two allele-count matrices")
    cli.add_argument("--out",type=Path,required=True)
    args=cli.parse_args()
    run(args.run,args.clusters or (args.run/"clusters.tsv"),args.vcf,args.out)
