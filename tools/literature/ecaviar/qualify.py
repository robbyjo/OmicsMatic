"""Compare four study-derived original eCAVIAR runs and all exported values with the integrated CLI."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

from original_control import NAMES, PIN, read_table

RAW = [f"ecaviar_{trait}{suffix}" for trait in (1,2) for suffix in (".log","_post","_hist","_set")] + ["ecaviar_col"]


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024**2), b""):
            h.update(block)
    return h.hexdigest()


def command(work, jar, binary, label, cap):
    ctrl = work / "control"
    source = work / ("caviar-" + PIN) / "CAVIAR-C++/sample_data"
    dest = work / ("packaged-" + label)
    mode = "ids"
    axis = ctrl / "ids.tsv"
    inputs = {k:source/v for k,v in NAMES.items()}
    if label in ("transformed-c2","wrong-axis"):
        mode, axis = "alleles", ctrl/"axis.tsv"
        inputs = {trait+"_"+ext:ctrl/(trait+("-annotated.tsv" if ext=="z" else ".ld"))
                  for trait in ("gwas","qtl") for ext in ("z","ld")}
    elif label == "positive-c2":
        path = work/"positive-control"
        axis = path/"ids.tsv"
        inputs = {trait+"_"+ext:path/(trait+"."+ext) for trait in ("gwas","qtl") for ext in ("z","ld")}
    cmd = [os.environ.get("JAVA","java"), "-XX:ActiveProcessorCount=1", "-Xmx512m", "-jar", str(jar), "ecaviar",
           "--alignment", mode, "--executable", str(binary), "--max-causal", str(cap), "--rho", "0.95", "--out", str(dest)]
    for trait in ("gwas","qtl"):
        cmd += ["--"+trait+"-z",str(inputs[trait+"_z"]), "--"+trait+"-ld",str(inputs[trait+"_ld"]),
                "--"+trait+"-ld-variants",str(ctrl/"wrong-axis.tsv" if label=="wrong-axis" and trait=="qtl" else axis)]
    return cmd, dest


def verify(work, label, cap, folder):
    results = folder/"results"
    original = work/("direct-"+label)
    records = {}
    for filename in RAW:
        a, b = original/filename, results/filename
        if a.read_bytes() != b.read_bytes():
            raise ValueError("Original and packaged bytes differ: " + label + " " + filename)
        records[filename] = dict(bytes=a.stat().st_size, sha256=digest(a))
    sets = [set(r[0] for r in read_table(original/f"ecaviar_{i}_set")) for i in (1,2)]
    col = read_table(original/"ecaviar_col")[1:]
    printed = {r[0]:float(r[2]) for r in col}
    mx = max(printed.values())
    ties = sum(p == mx for p in printed.values())
    truth = lambda value: str(value).lower()
    with (results/"locus-variants.tsv").open() as stream:
        variants = list(csv.DictReader(stream, delimiter="\t"))
    if len(variants) != len(col):
        raise ValueError("Incorrect per-variant count")
    for r,(name,val) in zip(variants,printed.items()):
        g, q = name in sets[0], name in sets[1]
        if (r["rsid"],r["gwas_set"],r["qtl_set"],r["shared_set"],float(r["clpp"]),r["maximum_clpp"]) != (
                name,truth(g),truth(q),truth(g and q),val,truth(val==mx)):
            raise ValueError("Wrong derived row in " + label)
    with (results/"locus-summary.tsv").open() as stream:
        summaries = list(csv.DictReader(stream,delimiter="\t"))
    summary, = summaries
    expected = [len(col), len(sets[0]), len(sets[1]), len(sets[0]&sets[1]), mx, ties]
    if [float(summary[k]) for k in ("variants","gwas_set_size","qtl_set_size","shared_set_size","maximum_clpp","variants_at_maximum")] != expected:
        raise ValueError("Derived locus summary differs")
    hist = [list(map(float,read_table(original/f"ecaviar_{i}_hist")[0])) for i in (1,2)]
    if any(len(r)!=cap+1 for r in hist):
        raise ValueError("Unexpected histogram width")
    warnings = (folder/"WARNINGS.md").read_text() if (folder/"WARNINGS.md").is_file() else ""
    return dict(raw_outputs=records, originals_byte_identical=len(records), checked_variant_rows=len(variants),
                gwas_set_size=len(sets[0]), qtl_set_size=len(sets[1]), shared_set_size=len(sets[0]&sets[1]),
                maximum_clpp=mx, variants_at_maximum=ties, histogram_sums=[sum(r) for r in hist],
                normalized_posterior_column_sums=[sum(float(r[1]) for r in read_table(original/f)[1:]) for f in ("ecaviar_1_post","ecaviar_2_post","ecaviar_col")],
                warnings=warnings.splitlines()[2:])


def main(work, jar, binary):
    report = dict(jar_sha256=digest(jar), executable_sha256=digest(binary), source_commit=PIN, cases={})
    for label,cap in (("source-c2",2),("source-c3",3),("transformed-c2",2),("positive-c2",2),("wrong-axis",2)):
        cmd, folder = command(work, jar, binary, label, cap)
        with (work / (label+".log")).open("xb") as stream:
            run = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
        if label == "wrong-axis":
            if run.returncode != 2 or (folder/"results").exists():
                raise ValueError("Incorrect handling of allele mismatch")
            report["deliberate_allele_mismatch"] = dict(exit_code=run.returncode, scientific_results_emitted=False,
                warning=(folder/"WARNINGS.md").read_text().strip())
        else:
            if run.returncode:
                raise ValueError("Packaged run failed. Inspect " + str(folder/"WARNINGS.md"))
            report["cases"][label] = verify(work, label, cap, folder)
    return report


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("work","jar","executable","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args()
    result=main(a.work.resolve(),a.jar.resolve(),a.executable.resolve())
    with a.out.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
