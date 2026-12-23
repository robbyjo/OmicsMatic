"""Rebuild the P212 frequency joins from the hash-pinned published tables, offline."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from decimal import Decimal
from pathlib import Path
import re
import subprocess

from study_compare import BOOK, GENE, S2, key, tsv, workbook

HERE = Path(__file__).resolve().parent
REF = HERE.parents[2] / "docs/literature/apex/STUDY-REFERENCES.json"
METAL = ["MarkerName", "Allele1", "Allele2", "Freq1"]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerows(rows)


def frequency(value):
    # Workbook XML contains binary serialization noise at the last decimal places.
    return Decimal(str(float(value)))


def run(args, name, scope, results, metal, expected, unused=None):
    folder = args.out / name
    folder.mkdir()
    write(folder / "results.tsv", results)
    write(folder / "metal.tsv", metal)
    cmd = [args.java, "-jar", str(args.jar.resolve()), "apex-qtl", "frequencies",
           "--results", "results.tsv", "--metal", "metal.tsv", "--build", "GRCh38",
           "--scope", scope, "--out", "joined"]
    p = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, timeout=180)
    check(p.returncode == 0, p.stderr)
    output = folder / "joined"
    with (output / "annotated.tsv").open(encoding="utf-8", newline="") as f:
        records = list(csv.reader(f, delimiter="\t"))
    check(records[0] == results[0] + ["metal_eaf", "metal_alignment"], "Unexpected header")
    check([r[:-2] for r in records] == results, "Result fields or order changed")
    check(len(records) == len(expected) + 1, "Dropped or added results")
    errors = []
    modes = Counter()
    for row, (eaf, mode) in zip(records[1:], expected, strict=True):
        check(row[-1] == mode, "Unexpected orientation for " + row[2])
        modes[mode] += 1
        errors.append(abs(Decimal(row[-2]) - eaf))
    extras = tsv(output / "unused.tsv")
    check([r["MarkerName"] for r in extras] == ([] if unused is None else [unused]),
          "Unexpected unused frequency keys")
    if unused:
        check("unused.tsv" in p.stderr and "unused.tsv" in (output / "WARNINGS.md").read_text(),
              "Missing unused-marker warning")
    else:
        check(not (output / "WARNINGS.md").exists(), "Unexpected warnings")
    check(max(errors) <= (Decimal("0.0005") if unused else 0), "Frequency discrepancy")
    return {"scope": scope, "signals": len(expected), "frequency_rows": len(metal)-1,
            "alignment": dict(modes), "unused": len(extras), "max_abs_error": str(max(errors)),
            "tables": {f.name: sha(f) for f in sorted(output.glob("*.tsv"))}}


def locus(args, book, joint, region):
    """S4 labels the expression-increasing allele. The S2 joint effect can be negative."""
    s4 = book["S4"]
    check([r["A"].strip() for r in s4[4:7]] == ["FUSION", "GTEx", "Meta-analysis"], "S4 cohort order")
    leads = {r["L"].split(":")[0]: r for r in joint.values() if r["B"] == GENE}
    check(set(leads) == {"1","2","3"}, "Unexpected SH3RF2 lead count")
    results = [["gene","build","variant","signal","beta","se","joint_p"]]
    metal, expected, details = [METAL], [], {}
    for rank, column in enumerate("BCDE", 1):
        chrom, pos, ea = re.fullmatch(r"chr(\d+):(\d+) \(([ACGT])\)", s4[3][column]).groups()
        rs = s4[2][column]
        f, g, pooled = (frequency(s4[i][column]) for i in (4,5,6))
        equal = (f + g) / 2
        nominal = (296*f + 706*g) / 1002
        # Both inputs and the displayed pooled value are rounded to three places.
        compatible = abs(equal - pooled) <= Decimal("0.001")
        by_size = abs(nominal - pooled) <= Decimal("0.001")
        check(compatible and not by_size, "Changed S4 rounding comparison")
        matches = {(r["EA"],r["NEA"],r["EAF"]) for r in region
                   if r["gene"] == GENE and r["SNP_hg38"].split("_")[:2] == [chrom,pos]}
        check(len(matches) == 1, "Ambiguous archive allele at " + rs)
        alt, ref, saved = matches.pop()
        check(ea in (ref,alt), "S4 allele absent at " + rs)
        other = ref if alt == ea else alt
        aligned = pooled if alt == ea else 1 - pooled
        check(abs(aligned - Decimal(saved)) <= Decimal("0.0005"), "S4 versus archive at " + rs)
        marker = ":".join([chrom,pos,other,ea])
        metal.append([marker,ea,other,str(pooled)])
        if rank <= 3:
            row = leads[str(rank)]
            check([row[k] for k in "CDEF"] == [chrom,pos,alt,ref], "S2 lead orientation")
            check(frequency(row["G"]) == Decimal(saved), "S2 versus archive")
            check((float(row["H"]) > 0) == (alt == ea), "Expression direction")
            results.append([GENE,"GRCh38",":".join([chrom,pos,ref,alt]),str(rank),
                            row["H"],row["I"],row["J"]])
            expected.append((Decimal(saved),"DIRECT" if alt == ea else "SWAPPED"))
        details[rs] = {"meta_lead_rank": rank if rank <= 3 else None, "S4_allele": ea,
                       "S4_pooled": str(pooled), "archive_allele": alt, "archive_eaf": saved,
                       "aligned_S4": str(aligned), "equal_mean": str(equal),
                       "cohort_size_mean": format(nominal, ".9f"),
                       "compatible_with_equal_weights": compatible,
                       "compatible_with_nominal_sizes": by_size}
    check(list(details) == ["rs340057","rs2097969","rs4913059","rs72818497"], "Check S4 order")
    return run(args, "sh3rf2", "variant", results, metal, expected, marker), details


def verify(args):
    refs = json.loads(REF.read_bytes())["members"]
    for name, entry in refs.items():
        path = (args.sources if name.startswith("sources/") else args.selected) / Path(name).name
        check(sha(path) == entry["sha256"], "Unexpected source bytes in " + str(path))
    book = workbook(args.sources / BOOK)
    signals = [r for r in book["S2"] if r.get("B","").startswith("ENSG")]
    joint = {(r["B"], "_".join([r["C"],r["D"],*sorted([r["E"],r["F"]])])): r for r in signals}
    released = tsv(args.sources / S2)
    deposited = {key(r): r for r in released}
    isolated = tsv(args.selected / "isolated-all-lead-variants.tsv.gz")
    marginal = tsv(args.selected / "marginal-all-lead-variants.tsv.gz")
    check(len(joint) == len(released) == len(signals) == 18818, "Incomplete S2")
    check(joint.keys() == deposited.keys(), "Mismatched S2 keys")
    for data in [isolated,marginal]:
        check(len(data) == len(joint) and {(r["gene"],r["SNP_hg38"]) for r in data} == joint.keys(),
              "Incomplete archive coverage")
    args.out.mkdir()
    by_gene = [METAL]
    shared = {}
    for r in isolated:
        site = r["SNP_hg38"]
        a, b = site.split("_")[2:]
        check(sorted([r["EA"],r["NEA"]]) == [a,b], "Unexpected isolated alleles")
        by_gene.append([r["gene"]+"|"+site.replace("_",":"),r["EA"],r["NEA"],r["EAF"]])
        # Deliberately orient the shared table to the lexically last allele to test swaps.
        value = Decimal(r["EAF"])
        if r["EA"] != b:
            value = 1 - value
        check(shared.setdefault(site,value) == value, "Inconsistent shared marker frequency")
    check(len(shared) == 18100, "Unexpected marker count")
    by_variant = [METAL]
    for site, value in sorted(shared.items()):
        a, b = site.split("_")[2:]
        by_variant.append([site.replace("_",":"),b,a,str(value)])
    results = [["gene","build","variant","signal","beta","se","joint_p","studies"]]
    expected, rounded = [], []
    for k, r in joint.items():
        variant = ":".join(r[i] for i in "CDFE")
        results.append([r["B"],"GRCh38",variant,*[r[i] for i in "LHIJK"]])
        value = frequency(r["G"])
        expected.append((value,"DIRECT"))
        check(deposited[k]["EA"] == r["E"] and deposited[k]["NEA"] == r["F"], "S2 text orientation")
        rounded.append(abs(Decimal(deposited[k]["EAF"]) - value))
    check(max(rounded) <= Decimal("0.005"), "S2 text outside rounding tolerance")
    full = run(args, "joint", "gene", results, by_gene, expected)
    results, expected = [["gene","build","variant","beta","se","pval","studies"]], []
    for r in marginal:
        site = r["SNP_hg38"]
        row = joint[(r["gene"],site)]
        check([r["EA"],r["NEA"]] == [row["E"],row["F"]], "Marginal orientation")
        results.append([r["gene"],"GRCh38",":".join([r["chr"],r["pos"],r["NEA"],r["EA"]]),
                        *[r[i] for i in ("beta","se","pval","studies")]])
        expected.append((frequency(row["G"]),"DIRECT" if r["EA"] == site.split("_")[-1] else "SWAPPED"))
    marginal_check = run(args, "marginal", "variant", results, by_variant, expected)
    region = tsv(args.selected / "isolated-SH3RF2.tsv.gz")
    example, details = locus(args, book, joint, region)
    return {"joint": full, "marginal": marginal_check, "sh3rf2": example, "S4": details,
            "genes": len({k[0] for k in joint}), "missing_joint_p": sum(r["J"]=="NA" for r in signals),
            "indel_rows": sum(len(r["E"]) != len(r["F"]) for r in signals),
            "max_S2_text_EAF_rounding": str(max(rounded))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for arg in ("jar","sources","selected","out"):
        parser.add_argument("--"+arg, required=True, type=Path)
    args = parser.parse_args()
    report = {"jar_sha256": sha(args.jar), "validation": verify(args)}
    (args.out / "checked.json").write_text(json.dumps(report, indent=2, sort_keys=True)+"\n", encoding="utf-8")
