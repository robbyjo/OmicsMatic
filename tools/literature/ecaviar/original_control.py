"""Prepare direct original controls for the published IGAP GWAS and CARDIOGENICS ARHGEF12 eQTL."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess

PIN = "135b58baffac92b5e9b45f8db78315a9b4d713bc"
NAMES = {
    "gwas_z": "GWAS.MC.AD.IGAP.stage1.hg19.chr.11.121344805.121517613.CHRPOSREFALT.Z.txt",
    "gwas_ld": "GWAS.ADGC.MC.AD.IGAP.stage1.hg19.chr.11.121344805.121517613.CHRPOSREFALT.LD.ld",
    "qtl_z": "eQTL.CARDIOGENICS.MC.AD.IGAP.stage1.hg19.chr.11.121344805.121517613.CHRPOSREFALT.ILMN_1810712.NM_015313.1.ARHGEF12.Z.txt",
    "qtl_ld": "eQTL.CARDIOGENICS.MC.AD.IGAP.stage1.hg19.chr.11.121344805.121517613.CHRPOSREFALT.LD.ld",
}
HEADER = ["rsid", "chromosome", "position", "allele1", "allele2"]


def read_table(path):
    return [line.split() for line in path.read_text().splitlines() if line.strip()]


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def execute(binary, files, directory, cap):
    directory.mkdir()
    cmd = [str(binary), "-z", str(files["gwas_z"]), "-l", str(files["gwas_ld"]), "-z", str(files["qtl_z"]),
           "-l", str(files["qtl_ld"]), "-o", "ecaviar", "-c", str(cap), "-r", "0.95", "-f", "1"]
    with (directory / "original.log").open("xb") as log:
        subprocess.run(cmd, cwd=directory, stdout=log, stderr=subprocess.STDOUT, check=True)
    return sorted(f.name for f in directory.glob("ecaviar*"))


def prepare(work, binary):
    source = work / ("caviar-" + PIN) / "CAVIAR-C++/sample_data"
    baseline = {key: source / name for key, name in NAMES.items()}
    data = {key: read_table(path) for key, path in baseline.items()}
    ids = [r[0] for r in data["gwas_z"]]
    if ids != [r[0] for r in data["qtl_z"]] or len(set(ids)) != len(ids) or len(ids) != 75:
        raise ValueError("Original paired-study locus membership changed")
    if any(len(data[k]) != len(ids) or any(len(row) != len(ids) for row in data[k]) for k in ("gwas_ld", "qtl_ld")):
        raise ValueError("Unexpected original LD dimensions")
    control = work / "control"
    control.mkdir()
    write(control / "ids.tsv", [[v] for v in ids])
    # Change both studies consistently. The original LD files have no external allele labels;
    # this is a controlled sign/ordering test, not evidence on the original coded-allele choice.
    order = list(reversed(range(len(ids))))
    sign = [-1 if i % 5 == 0 else 1 for i in range(len(ids))]
    axis = []
    for i in order:
        chrom, pos, ref, alt = ids[i].split(":")
        a1, a2 = (ref, alt) if sign[i] == 1 else (alt, ref)
        axis.append([ids[i], chrom, pos, a1, a2])
    write(control / "axis.tsv", [HEADER, *axis])
    bad_axis = [r.copy() for r in axis]
    bad_axis[0][3], bad_axis[0][4] = bad_axis[0][4], bad_axis[0][3]
    write(control / "wrong-axis.tsv", [HEADER, *bad_axis])
    transformed = {}
    for trait in ("gwas", "qtl"):
        zs = [[ids[i], str(Decimal(data[trait + "_z"][i][1]) * sign[i])] for i in order]
        z_path = control / (trait + ".z")
        write(z_path, zs)
        write(control / (trait + "-annotated.tsv"), [HEADER + ["z"], *[r + [z[1]] for r,z in zip(axis,zs)]])
        ld_path = control / (trait + ".ld")
        write(ld_path, ([str(Decimal(data[trait + "_ld"][i][j]) * sign[i] * sign[j]) for j in order] for i in order))
        transformed[trait + "_z"], transformed[trait + "_ld"] = z_path, ld_path
    runs = {}
    for name, files, cap in [("source-c2", baseline, 2), ("source-c3", baseline, 3), ("transformed-c2", transformed, 2)]:
        runs[name] = execute(binary, files, work / ("direct-" + name), cap)
    return dict(source_commit=PIN, original_files={k: dict(name=v.name, bytes=v.stat().st_size,
                sha256=hashlib.sha256(v.read_bytes()).hexdigest()) for k,v in baseline.items()}, variants=len(ids),
                transformed_order="Reversed both study orders and both axes of each LD matrix.",
                transformed_signs=sum(s < 0 for s in sign),
                sign_rule="Reversed the coded alleles and signed Z at every fifth zero-based variant in both studies; LD transformed by D R D.",
                direct_result_files=runs)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", required=True, type=Path)
    cli.add_argument("--executable", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    results = prepare(args.work.resolve(), args.executable.resolve())
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(results, stream, indent=2)
        stream.write("\n")
