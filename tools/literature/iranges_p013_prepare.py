"""Prepare and verify the eight public P013 interval inputs without reading genomic sequence."""
import argparse
from collections import Counter,defaultdict
from hashlib import sha256
import json
from pathlib import Path

HEADER="id\tseqnames\tstart\tend\tstrand\n"


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--authors",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    meta=json.loads((a.authors/"sources.json").read_text())
    chrom={k:int(v) for k,v in (row.split() for row in (a.authors/"mm9.chrom.sizes").read_text().splitlines())}
    with (a.out/"seqlengths.tsv").open("x") as f:
        f.write("seqnames\tlength\n")
        for name,length in chrom.items():f.write(f"{name}\t{length}\n")
    selected=defaultdict(set)
    jobs=[]
    with (a.out/"jobs.tsv").open("x") as manifest:
        manifest.write("case\tfile\tflank\tline\n")
        for j in meta["jobs"]:
            label=f"line{j['line']}"
            folder=a.out/label;folder.mkdir()
            f=a.authors/j["file"]
            assert sha256(f.read_bytes()).hexdigest()==meta["sources"][f.name]["sha256"]
            seen=defaultdict(set);n=outside=0;groups=Counter();drop=[]
            flank=j["flank"]
            with f.open() as source, (folder/"literal.tsv").open("x") as data, (folder/"expected.tsv").open("x") as ref:
                data.write(HEADER);ref.write(HEADER)
                for n,line in enumerate(source,1):
                    seq,start,end=line.rstrip().split("\t")
                    s,e=int(start),int(end)
                    if e!=s+1 or not 1<=s<e<=chrom[seq]:raise ValueError((f,n,line))
                    selected[seq].add(s);seen[seq].add(s);groups[seq]+=1
                    data.write(f"row{n}\t{seq}\t{s}\t{e}\t+\n")
                    left,right=s-flank,s+flank-1
                    if left<1 or right>chrom[seq]:
                        outside+=1;drop.append(n)
                    else:
                        ref.write(f"row{n}\t{seq}\t{left}\t{right}\t+\n")
            jobs.append({**j,"case":label,"rows":n,"distinct":sum(map(len,seen.values())),
                         "chromosomes":len(groups),"bed_one_bp":n,"literal_iranges_two_bp":n,
                         "named_mm9_dropped":outside,"dropped_input_row_numbers":drop,
                         "retained":n-outside,"width":2*flank,"output_sha256":sha256((folder/"expected.tsv").read_bytes()).hexdigest()})
            manifest.write(f"{label}\t{f.resolve()}\t{flank}\t{j['line']}\n")
    baseline=a.authors/"MEFMNase_merged_nuc_dyad_positions.bed"
    remaining={k:set(v)for k,v in selected.items()}
    h=sha256();source_counts=Counter();widths=Counter()
    with baseline.open("rb") as inp:
        for line in inp:
            h.update(line);seq,s,e=line.split();seq=seq.decode();p=int(s)
            widths[int(e)-p]+=1; source_counts[seq]+=1
            if seq in remaining:remaining[seq].discard(p)
    if h.hexdigest()!=meta["sources"][baseline.name]["sha256"]:raise ValueError("Wrong complete baseline")
    misses=sum(map(len,remaining.values()))
    folder=a.out/"width160";folder.mkdir()
    n=0
    with (folder/"one-base.tsv").open("x") as inp,(folder/"expected.tsv").open("x") as exp:
        inp.write(HEADER);exp.write(HEADER)
        for chrom_name in sorted(selected):
            for s in sorted(selected[chrom_name]):
                n+=1;center=s+1
                inp.write(f"dyad{n}\t{chrom_name}\t{center}\t{center}\t+\n")
                exp.write(f"dyad{n}\t{chrom_name}\t{center-80}\t{center+79}\t+\n")
    info={"jobs":jobs,"all_rows":sum(j["rows"] for j in jobs),"all_retained":sum(j["retained"] for j in jobs),
          "all_dropped":sum(j["named_mm9_dropped"] for j in jobs),"distinct_across_jobs":n,
          "baseline_distinct_selected_coordinates_absent":misses,"baseline_distinct_selected_coordinates_present":n-misses,
          "complete_baseline_records":sum(source_counts.values()),"complete_baseline_chromosomes":len(source_counts),
          "complete_baseline_bed_width_counts":dict(widths),"baseline_sha256":h.hexdigest(),
          "width160_declared_centered_resize_sha256":sha256((folder/"expected.tsv").read_bytes()).hexdigest()}
    (a.out/"input-audit.json").write_text(json.dumps(info,indent=2)+"\n")


if __name__=="__main__":
    main()
