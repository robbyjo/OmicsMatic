"""Compare three direct/packaged Verkko assemblies and two native mouse FASTA summaries.

Run in a validation directory prepared as described in docs/literature/verkko/reproduce.md.
"""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path.cwd()


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def table(path):
    with path.open() as source:
        return {r["level"]:{key:int(v) for key,v in r.items() if key!="level"}
                for r in csv.DictReader(source,delimiter="\t")}


def covered(intervals):
    end = count = 0
    for left,right in sorted(intervals):
        count += max(0, right-max(left,end))
        end = max(end,right)
    return count


def align(fasta, reference, aligner):
    text = subprocess.check_output([aligner,"-cx","asm5","--secondary=no",str(reference),str(fasta)],text=True)
    hits = [s.split("\t") for s in text.splitlines()]
    if not hits:
        raise ValueError(f"No alignment for {fasta} against {reference}")
    metrics = {}
    for target in sorted({h[5] for h in hits}):
        group = [h for h in hits if h[5]==target]
        matches = sum(int(h[9]) for h in group)
        aligned = sum(int(h[10]) for h in group)
        metrics[target] = dict(reference_bp=int(group[0][6]),reference_covered_bp=covered(
            (int(h[7]),int(h[8])) for h in group),alignment_matches=matches,alignment_columns=aligned,
            alignment_identity=matches/aligned,alignments=len(group))
    return metrics


def compare(label, direct, packaged, reference, aligner, names):
    out = {}
    for name in names:
        src,dst = direct/(name+".fasta"),packaged/(name+".fasta")
        summ = table(packaged/(name+"-statistics.tsv"))
        out[name] = dict(direct_sha256=sha(src),packaged_sha256=sha(dst),byte_equal=sha(src)==sha(dst),
                         statistics=summ,direct_mapping=align(src,reference,aligner),
                         packaged_mapping=align(dst,reference,aligner))
    for key,v in out.items():
        for mode in ("direct_mapping","packaged_mapping"):
            mappings = v[mode].values()
            best = max(mappings,key=lambda h:h["reference_covered_bp"])
            if best["reference_covered_bp"]/best["reference_bp"] < 0.90 or best["alignment_identity"] < 0.98:
                raise ValueError(f"Insufficient reference agreement: {label} {key} {mode} {best}")
    return out


def mouse(name):
    n = json.loads(Path(name+"-report.json").read_text())["reports"][0]["assembly_stats"]
    own = table(Path(name+"-stats/results/assembly-statistics.tsv"))
    values = {}
    for level in ("scaffold","contig"):
        for field,upstream in [("count","number_of_"+level+"s"),("N50_bp",level+"_n50"),("L50",level+"_l50"),
                               ("bases","total_sequence_length" if level=="scaffold" else "total_ungapped_length")]:
            values[level+"_"+field]=[own[level][field],int(n[upstream])]
    values["GC_bases"] = [own["scaffold"]["GC_bases"],int(n["gc_count"])]
    return dict(statistics=own,native_ncbi_pairs=values,
                differences={k:v for k,v in values.items() if v[0]!=v[1]})


def main():
    aligner=sys.argv[1]
    result={"full_mouse_assemblies":{s:mouse(s) for s in ["C57","CAST"]},"assemblies":{}}
    for tag in ["131","20"]:
        result["assemblies"]["k12-"+tag]=compare(tag,Path("k12-"+tag+"-direct"),Path("k12-"+tag+"-package/results"),
                                                  Path("K12-MG1655.fa"),aligner,["assembly"])
    t=Path("trio3")
    reference=t/"parents.fa"
    reference.write_bytes((t/"parent1.fa").read_bytes()+(t/"parent2.fa").read_bytes())
    result["assemblies"]["mouse-trio"]=compare("trio",t/"direct",t/"package/results",reference,aligner,
                                               ["assembly","assembly.haplotype1","assembly.haplotype2"])
    result["trio_truth"]=json.loads((t/"truth.json").read_text())
    negative=Path("trio2")
    direct=(negative/"direct/4-processONT/combined-edges-uniques.gfa")
    wrapped=(negative/"work/assembly/4-processONT/combined-edges-uniques.gfa")
    if not (direct.is_file() and wrapped.is_file() and direct.stat().st_size==wrapped.stat().st_size==0
            and (negative/"package/WARNINGS.md").is_file() and not (negative/"package/results").exists()):
        raise ValueError("Expected an upstream failure on the disconnected, unmodified diploid control")
    result["disconnected_trio"]={"truth":json.loads((negative/"truth.json").read_text()),
            "stage":"4-processONT step 3b","graph_edge_records":0,"direct_exit":1,"packaged_exit":2,
            "published_results":False}
    result["packaged_jar_sha256"]=sha(Path("omicsmatic-0.4.1.jar"))
    result["controls"]=json.loads(Path("controls.json").read_text())
    Path("comparison.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
