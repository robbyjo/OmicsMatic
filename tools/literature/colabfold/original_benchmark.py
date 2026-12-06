"""Rebuild the small wild-type human reference inputs and compare complete original products."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess

CASES = {
    "mono": ("JAG1_DSL", "JAG1", 1, 1, 0, 0),
    "complex": ("JAG1_DSL_NOTCH2_EGF12", "JAG1-NOTCH2", 1, 1, 0, 0),
    "orthologs": ("JAG1_NOTCH2_orthologs", "JAG1-NOTCH2", 2, 1, 0, 0),
    "apob": ("APOB_mature_N58", "APOB", 1, 0, 7, 1),
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def inputs(refs, dest):
    records = {f.stem: json.loads(f.read_text()) for f in refs.glob("*.json") if f.stem in
               ("P78504", "Q04721", "Q9QXX0", "O35516", "Q63722", "Q9QW30", "P04114")}
    dest.mkdir(exist_ok=True)
    pairs = [("P78504","Q04721"),("Q9QXX0","O35516"),("Q63722","Q9QW30")]
    rows = []
    for pair in pairs:
        seqs = []
        for acc, label in zip(pair, ("DSL","EGF-like 12")):
            protein = records[acc]
            feature = next(f for f in protein["features"] if f.get("description","").split(";")[0] == label)
            loc = feature["location"]
            seqs.append(protein["sequence"]["value"][loc["start"]["value"]-1:loc["end"]["value"]])
        rows.append(seqs)
    a,b = rows[0]
    sizes = (len(a), len(b))
    if not all(tuple(map(len,s)) == sizes for s in rows):
        raise ValueError("Ortholog domain lengths differ from the defined ungapped alignment.")
    preamble = f"#{sizes[0]},{sizes[1]}\t1,1\n"
    (dest/"JAG1_DSL.a3m").write_text(">sp|P78504|JAG1_HUMAN/185-229\n"+a+"\n")
    (dest/"JAG1_DSL_NOTCH2_EGF12.a3m").write_text(
        preamble+">101\t102\n"+a+b+"\n>101\n"+a+"-"*len(b)+"\n>102\n"+"-"*len(a)+b+"\n")
    orth = preamble + "".join(">"+"\t".join(ids)+"\n"+"".join(s)+"\n" for ids,s in zip(pairs,rows))
    for i in range(2):
        for ids,s in zip(pairs, rows):
            orth += ">"+ids[i]+"\n"+(s[0]+"-"*len(b) if i==0 else "-"*len(a)+s[1])+"\n"
    (dest/"JAG1_NOTCH2_orthologs.a3m").write_text(orth)
    (dest/"APOB_mature_N58.a3m").write_text(">P04114/28-85\n"+records["P04114"]["sequence"]["value"][27:85]+"\n")


def predict(case, runtime, alignment, output, jar=None):
    name, target, models, recycles, seed, relax = CASES[case]
    msa = alignment / (name + ".a3m")
    args = ["--data",str(runtime/"data"),"--num-models",str(models),"--num-recycle",str(recycles),
            "--num-seeds","1","--random-seed",str(seed),"--num-relax",str(relax),"--max-msa","8:16"]
    if jar:
        cmd = ["java","-jar",str(jar),"colabfold","predict-original","--msa",str(msa),"--target",target,
               "--runtime-dir",str(runtime),"--out",str(output)]
    else:
        cmd = [str(runtime/"python/bin/colabfold_batch"),str(msa),str(output)]
    subprocess.run(cmd+args,check=True)


def pdb(path):
    atoms = {}
    for line in path.read_text().splitlines():
        if line.startswith("ATOM  "):
            key = (line[21], line[22:27], line[17:20], line[12:16].strip())
            if key in atoms:
                raise ValueError("Repeated atom in test structure")
            atoms[key] = tuple(float(line[i:i+8]) for i in (30,38,46))
    if not atoms:
        raise ValueError("No atom coordinates")
    return atoms


def coordinates(before, after):
    a,b = pdb(before),pdb(after)
    if a.keys() != b.keys():
        raise ValueError("Atom labels differ between compared structures")
    distances = {k:sum((x-y)**2 for x,y in zip(a[k],b[k])) for k in a}
    heavy = [v for k,v in distances.items() if not k[3].startswith("H")]
    ca = [v for k,v in distances.items() if k[3]=="CA"]
    return {"atoms":len(a),"heavy_atoms":len(heavy),"alpha_carbons":len(ca),
            "all_atom_unaligned_rms_angstrom":math.sqrt(statistics.mean(distances.values())),
            "heavy_atom_unaligned_rms_angstrom":math.sqrt(statistics.mean(heavy)),
            "ca_unaligned_rms_angstrom":math.sqrt(statistics.mean(ca)),"max_atom_distance_angstrom":math.sqrt(max(distances.values())),
            "byte_identical":sha(before)==sha(after)}


def compare(old, new):
    models = []
    for score in sorted(old.glob("*_scores_rank_*.json")):
        compared = new/score.name
        obj = json.loads(score.read_text())
        if sha(score) != sha(compared):
            raise ValueError("Full original ranked score JSON differs: " + score.name)
        name = score.name.replace("_scores_","_unrelaxed_").replace(".json",".pdb")
        coords = coordinates(old/name, new/name)
        if not coords["byte_identical"]:
            raise ValueError("Unrelaxed atom coordinates differ")
        models.append({"ranked_file":score.name, "score_file_byte_identical":True, "residues":len(obj["plddt"]),
                       "pae_cells":sum(map(len,obj["pae"])),"mean_plddt":statistics.mean(obj["plddt"]),
                       "ptm":obj["ptm"],"iptm":obj.get("iptm"),"structure":coords})
    if not models or len(list(new.glob("*_scores_rank_*.json")))!=len(models):
        raise ValueError("Incomplete model result")
    other = sorted(old.glob("*.png")) + sorted(old.glob("*predicted_aligned_error*.json")) + sorted(old.glob("*.a3m"))
    if not all(sha(f)==sha(new/f.name) for f in other):
        raise ValueError("A source A3M, figure or full aligned-error matrix changed")
    relax = [coordinates(f,new/f.name) for f in old.glob("*_relaxed_rank_*.pdb")]
    x,y = (json.loads((d/"config.json").read_text()) for d in (old,new))
    sd=[k for k in x.keys()|y.keys() if x.get(k)!=y.get(k)]
    if set(sd) - {"host_url"}:
        raise ValueError(f"Original model configuration differs: {sd}")
    return {"models":models,"source_figures_byte_identical":len(list(old.glob("*.png"))),
            "original_a3m_and_complete_aligned_error_byte_identical":True,"config_differences":sorted(sd),
            "integrated_amber":relax}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(required=True,dest="action")
    i=sub.add_parser("inputs");i.add_argument("refs",type=Path);i.add_argument("out",type=Path)
    i=sub.add_parser("predict");i.add_argument("case",choices=CASES);i.add_argument("runtime",type=Path)
    i.add_argument("inputs",type=Path);i.add_argument("out",type=Path);i.add_argument("--jar",type=Path)
    i=sub.add_parser("compare");i.add_argument("--jar",type=Path,required=True)
    i.add_argument("--case",action="append",nargs=3,required=True,metavar=("ID","DIRECT","PACKAGED"))
    i.add_argument("--relax",nargs=3,required=True,type=Path,metavar=("DIRECT","DIRECT_REPEAT","PACKAGED"))
    i.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if a.action=="inputs": inputs(a.refs,a.out)
    elif a.action=="predict": predict(a.case,a.runtime,a.inputs,a.out,a.jar)
    else:
        report={k:compare(Path(x),Path(y)) for k,x,y in a.case}
        first,rep,pack=a.relax
        report["separate_amber"]={"direct_vs_packaged":coordinates(first,pack),
                                  "direct_vs_direct_repeat":coordinates(first,rep),
                                  "scope":"OpenMM hydrogen placement is stochastic. Heavy atom sets and coordinates are compared without alignment."}
        a.out.write_text(json.dumps({"status":"PASS","jar_sha256":sha(a.jar),"cases":report},indent=2)+"\n")
