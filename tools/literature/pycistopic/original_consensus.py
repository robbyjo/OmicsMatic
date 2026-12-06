"""Compare pycisTopic consensus on overlapping group peaks, a blacklist and two chromosomes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

GROUPS = {
    "stromal": [("chr1",40,110,90,32), ("chr1",130,230,52,45), ("chr1",210,300,64,23),
                ("chr2",5,100,85,7), ("chr2",355,450,40,28)],
    "epithelial": [("chr1",30,110,83,40), ("chr1",180,240,55,28), ("chr1",680,740,99,30),
                   ("chr2",56,113,47,28), ("chr2",375,460,80,17)],
}

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def make_inputs(directory):
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "chrom.sizes").write_text("chr1\t800\nchr2\t680\n")
    (directory / "blacklist.bed").write_text("chr1\t690\t730\n")
    with (directory / "groups.tsv").open("x") as manifest:
        manifest.write("group\tnarrowpeak\n")
        for group, peaks in GROUPS.items():
            name = group + ".narrowPeak"
            manifest.write(f"{group}\t{name}\n")
            with (directory / name).open("x") as bed:
                for i, (chrom, start, end, score, summit) in enumerate(peaks, 1):
                    bed.write(f"{chrom}\t{start}\t{end}\t{group}_peak_{i}\t{score}\t.\t3\t{score/2}\t{score/4}\t{summit}\n")

def original(inputs, dest):
    import pandas as pd
    import pyranges as pr
    from pycisTopic.iterative_peak_calling import get_consensus_peaks
    from importlib.metadata import version
    assert version("pycisTopic") == "2.0a0"
    names = ["Chromosome","Start","End","Name","Score","Strand","FC_summit","-log10_pval","-log10_qval","Summit"]
    groups = {name: pr.PyRanges(pd.read_csv(inputs / (name + ".narrowPeak"), sep="\t", names=names)) for name in GROUPS}
    genome = pr.PyRanges(pd.DataFrame({"Chromosome":["chr1","chr2"],"Start":[0,0],"End":[800,680]}))
    frame = get_consensus_peaks(groups, 28, genome, str(inputs / "blacklist.bed")).df
    assert len(frame) > 2 and set(frame["Chromosome"].astype(str)) == {"chr1","chr2"}
    assert not ((frame["Chromosome"]=="chr1") & (frame["Start"]<730) & (frame["End"]>690)).any()
    frame.to_csv(dest, index=False, sep="\t", mode="x")

def compare(inputs, reference, run, jar, python):
    prior = {f: digest(f) for f in inputs.iterdir()}
    subprocess.run(["java","-jar",str(jar),"pycistopic","consensus","--peaks",str(inputs/"groups.tsv"),
                    "--chromsizes",str(inputs/"chrom.sizes"),"--blacklist",str(inputs/"blacklist.bed"),
                    "--half-width","28","--python",str(python),"--out",str(run)],check=True)
    assert prior == {f: digest(f) for f in inputs.iterdir()}
    table = run / "results/consensus.tsv"
    assert table.read_bytes() == reference.read_bytes()
    rows = reference.read_text().splitlines()
    assert (run / "results/consensus.bed").read_text().splitlines() == ["\t".join(r.split("\t")[:3]) for r in rows[1:]]
    summary = json.loads((run / "results/summary.json").read_bytes())
    assert summary["consensus_peaks"] == len(rows)-1 and sum(g["peaks"] for g in summary["group_inputs"]) == 10
    return dict(jar_sha256=digest(jar), result_sha256=digest(table), inputs={f.name:h for f,h in prior.items()},
                group_peak_counts=[5,5], consensus_peaks=len(rows)-1, all_columns_equal=True,
                chromosomes=2, blacklist_verified=True, input_files_preserved=True)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["inputs","original","compare"])
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--reference", type=Path)
    p.add_argument("--jar", type=Path)
    p.add_argument("--run", type=Path)
    p.add_argument("--python", type=Path, default=Path(sys.executable))
    args = p.parse_args()
    if args.step == "inputs": make_inputs(args.inputs)
    elif args.step == "original": original(args.inputs, args.reference)
    else: print(json.dumps(compare(args.inputs,args.reference,args.run,args.jar,args.python), indent=2))
