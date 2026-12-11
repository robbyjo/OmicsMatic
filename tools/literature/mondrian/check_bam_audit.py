"""Independent HTSlib comparison of the P011 header rosters and the first N alignments via samtools view."""
import argparse
import collections
import csv
import itertools
import json
import subprocess
from pathlib import Path


def oracle(file, run, released, n):
    header = subprocess.run(["samtools","view","--no-PG","-H",str(file)], capture_output=True,
                            text=True, check=True).stdout.splitlines()
    comments = [r[4:] for r in header if r.startswith("@CO\t")]
    declared = collections.Counter(c[3:] for c in comments if c.startswith("CB:"))
    rg = {field[3:] for r in header if r.startswith("@RG\t") for field in r.split("\t")[1:] if field.startswith("ID:")}
    counts = dict.fromkeys(("records","mapped","unmapped","duplicates","secondary","supplementary","with_CB",
                            "with_qname_cell","tag_name_disagreements","with_RG","unknown_RG"),0)
    tagged,named = collections.Counter(),collections.Counter()
    with subprocess.Popen(["samtools","view","--no-PG",str(file)], stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL,text=True) as proc:
        for line in itertools.islice(proc.stdout,n):
            fields = line.rstrip("\n").split("\t")
            flag = int(fields[1])
            tags = {f.split(":",2)[0]:f.split(":",2)[2] for f in fields[11:]}
            counts["records"] += 1
            counts["unmapped" if flag & 4 else "mapped"] += 1
            for bit,key in ((0x400,"duplicates"),(0x100,"secondary"),(0x800,"supplementary")):
                counts[key] += bool(flag & bit)
            suffix = fields[0].rsplit(":CB_",1)
            if len(suffix)==2:
                named[suffix[1]] += 1
                counts["with_qname_cell"] += 1
            if "CB" in tags:
                tagged[tags["CB"]] += 1
                counts["with_CB"] += 1
                counts["tag_name_disagreements"] += len(suffix)==2 and suffix[1]!=tags["CB"]
            if "RG" in tags:
                counts["with_RG"] += 1
                counts["unknown_RG"] += tags["RG"] not in rg
        proc.stdout.close()
    if counts["records"]!=n:
        raise ValueError(f"{run}: range contained too few alignments")
    expected = dict(counts,declared_cells=len(declared),cell_declarations=declared.total(),comments=len(comments),
                    program_records=sum(r.startswith("@PG\t") for r in header),read_groups=len(rg),
                    reference_sequences=sum(r.startswith("@SQ\t") for r in header),released_cells=len(released),
                    shared_cells=len(declared.keys() & released.keys()),header_only_cells=len(declared.keys()-released.keys()),
                    release_only_cells=len(released.keys()-declared.keys()),sampled_tagged_cells=len(tagged),
                    sampled_qname_cells=len(named),sampled_tagged_cells_outside_header=len(tagged.keys()-declared.keys()))
    cells = {c:(declared[c],tagged[c],named[c],released.get(c)) for c in declared.keys()|tagged.keys()|named.keys()|released.keys()}
    return expected,cells


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ranges",type=Path,required=True)
    ap.add_argument("--cells",type=Path,required=True)
    ap.add_argument("--records",type=int,default=1000)
    ap.add_argument("--java-results",type=Path,help="Parent of per-accession bam-audit directories")
    ap.add_argument("--out",type=Path,required=True)
    args = ap.parse_args()
    runs = json.loads((args.ranges/"BAM-RANGES.json").read_text())["ranges"]
    roster = collections.defaultdict(dict)
    with args.cells.open(newline="") as src:
        for r in csv.DictReader(src,delimiter="\t"):
            row = roster[r["run_accession"]]
            if r["cell_id"] in row:
                raise ValueError("Duplicate cell within a study run")
            row[r["cell_id"]] = int(r["released_support_rows"])
    out = dict(samtools=subprocess.check_output(["samtools","--version-only"],text=True).strip(),runs=[])
    for r in runs:
        run = r["run"]
        expected,cells = oracle(args.ranges/r["basename"],run,roster[run],args.records)
        if args.java_results:
            products = args.java_results/run/"products"
            observed = json.loads((products/"bam-summary.json").read_text())
            for k,v in expected.items():
                if observed.get(k)!=v:
                    raise ValueError(f"{run} {k}: expected {v}, got {observed.get(k)}")
            with (products/"cell_evidence.tsv").open(newline="") as src:
                got = {row["cell_id"]:(int(row["header_declarations"]),int(row["sampled_CB_records"]),
                       int(row["sampled_qname_cell_records"]),int(row["released_support_rows"]) if row["released_support_rows"] else None)
                       for row in csv.DictReader(src,delimiter="\t")}
            if got!=cells:
                raise ValueError(f"{run} cell memberships/counts differed")
        out["runs"].append(dict(run_accession=run,prefix_sha256=r["sha256"],**expected))
    out["scope"] = "Header and leading records in file order. Counts describe these byte ranges."
    out["java_comparison"] = "passed aggregates and all per-cell counts" if args.java_results else "pending"
    with args.out.open("x",encoding="utf8") as dst:
        dst.write(json.dumps(out,indent=2)+"\n")
