# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the P017 workflow outside Java, then audit the adapter against this independent run."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
from ete3 import Tree

WF = "clustalo_default-none-none-none"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def need(ok, message):
    if not ok:
        raise ValueError(message)


def command(args, folder, name, result=None):
    with (folder / (name + ".log")).open("xb") as log:
        if result is None:
            subprocess.run(args, stdout=log, stderr=subprocess.STDOUT, check=True)
        else:
            with result.open("xb") as out:
                subprocess.run(args, stdout=out, stderr=log, check=True)


def fasta(path):
    records = {}
    for row in path.read_text().splitlines():
        if row.startswith(">"):
            name = row[1:]
            need(name not in records, name)
            records[name] = ""
        else:
            records[name] += row
    need(len(records) > 1, path)
    return records


def compare_trees(tree, archived, names):
    a, b = Tree(str(tree)), Tree(str(archived))
    for t in (a, b):
        need(set(t.get_leaf_names()) == names and len(t) == len(names), tree)
    rf, maximum = a.robinson_foulds(b, unrooted_trees=True)[:2]
    return dict(unrooted_rf=rf, max_rf=maximum, same_topology=(rf == 0),
                same_newick=(tree.read_bytes() == archived.read_bytes()))


def run(a):
    rt = a.runtime.resolve()
    a.out.mkdir()
    os.environ.update(PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1",
                      LD_LIBRARY_PATH=str(rt / "bin"), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    cases = [("NUP62", a.inputs / "NUP62.aa.fa", a.inputs / "NUP62.nt.fa")]
    for p in sorted(a.inputs.glob("NOV*.faa")):
        cases.append((p.stem, p, None))
    need(len(cases) == 9, "Supply the eight family pairs and NUP62")
    results = {}
    for name, faa, nt in cases:
        print(name, flush=True)
        folder = a.out / name
        folder.mkdir()
        kind = "codon" if nt else "protein"
        if not a.jar:
            built = folder / "alignment"
            cmd = [rt / "env/bin/ete3", "build", "-a", faa]
            if nt:
                cmd.extend(["-n", nt])
            command(cmd + ["-o", built, "--tools-dir", rt / "bin", "--nt-switch-threshold", "0.0",
                           "--noimg", "--clearall", "--nochecks", "-w", WF, "--no-seq-rename",
                           "--cpu", "1", "--launch-time", "1", "-t", "1"], folder, "ete")
            prefix = built / WF / (faa.name + ".final_tree")
            aa = folder / "protein.fa"
            aa.write_bytes(Path(str(prefix) + ".fa").read_bytes())
            used = Path(str(prefix) + ".used_alg.fa")
            aligned = folder / (kind + ".fa")
            if nt:
                aligned.write_bytes(used.read_bytes())
            else:
                need(fasta(used) == fasta(aa), "ETE output mismatch")
            tree = folder / "tree.nwk"
            command([a.fasttree] + (["-nt"] if nt else []) + [aligned], folder, "fasttree", tree)
        else:
            dest = folder / "java"
            cmd = ["java", "-jar", a.jar, "ete3", "build", "--runtime", rt, "--protein", faa,
                   "--tree", kind, "--fasttree", a.fasttree, "--out", dest]
            if nt:
                cmd.extend(["--cds", nt])
            command(cmd + ["--no-config", "--no-log"], folder, "cli")
            aa, aligned = dest / "protein.fa", dest / (kind + ".fa")
            tree = dest / "fasttree/results/tree.nwk"
            ref = a.reference / name
            for file in (aa, aligned, tree):
                need(sha(file) == sha(ref / file.name), f"{name} changed {file.name}")
            need(json.loads((dest / "analysis-status.json").read_text())["status"] == "completed", name)
            need("placeholder" in (dest / "WARNINGS.md").read_text().lower() or
                 "dummy" in (dest / "WARNINGS.md").read_text().lower(), name)
        proteins, sequences = fasta(faa), fasta(aa)
        need({k: v.replace("-", "") for k, v in sequences.items()} == proteins, name)
        width, = set(map(len, sequences.values()))
        row = dict(sequences=len(sequences), aa_columns=width, protein_sha256=sha(aa),
                   input_sha256=sha(faa), tree_sha256=sha(tree), tree_input=kind)
        if nt:
            dna, codons = fasta(nt), fasta(aligned)
            need(proteins.keys() == dna.keys() == codons.keys(), name)
            for k, v in sequences.items():
                need(len(codons[k]) == 3 * width and codons[k].replace("-", "") == dna[k], k)
                for i, aa_char in enumerate(v):
                    triplet = codons[k][3*i:3*i+3]
                    need((aa_char == "-" and triplet == "---") or
                         (aa_char != "-" and "-" not in triplet), k)
            row.update(codon_sha256=sha(aligned), cds_sha256=sha(nt), codons=sum(map(len, proteins.values())))
            need(set(Tree(str(tree)).get_leaf_names()) == proteins.keys(), name)
        else:
            row["study"] = compare_trees(tree, faa.with_suffix(".nw"), proteins.keys())
        results[name] = row
        (a.out / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    if a.jar:
        need(results == json.loads((a.reference / "results.json").read_text()), "Result mismatch")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for opt in ("runtime", "out", "inputs", "fasttree", "jar", "reference"):
        ap.add_argument("--" + opt, type=Path, required=opt not in {"reference", "jar"})
    args = ap.parse_args()
    if bool(args.jar) != bool(args.reference):
        ap.error("Use --reference with --jar for an independent comparison.")
    run(args)
