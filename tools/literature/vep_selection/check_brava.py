#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare BRaVa transcript selection to an unmodified brava_create_annot.py.

Supply --script from the pinned public commit below. The two tools see the
same synthetic records as a split VEP table or a multiallelic CSQ VCF.
Only transcript selection is compared. SpliceAI placeholders are artificial.
"""
import argparse
import csv
import gzip
import hashlib
from itertools import permutations
import json
from pathlib import Path
import subprocess
import sys
import tempfile


COMMIT = "d3cf8d87d0c48b0ab66c11c59d5d60b5bed147c4"
SOURCE = f"https://github.com/BRaVa-genetics/variant-annotation/blob/{COMMIT}/SAIGE_annotations/scripts/brava_create_annot.py"
SCRIPT_SHA256 = "5fcde7025692c7b2889600d9fcfb67937d5d45583377e14d04ff3d7eb082ea42"
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
FORMAT = "Allele|Consequence|Gene|Feature_type|Feature|BIOTYPE|ALLELE_NUM|CANONICAL|MANE_SELECT"


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1048576), b""):
            sha.update(block)
    return sha.hexdigest()


def fixture(folder):
    vcf = ["##fileformat=VCFv4.2", f'##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: {FORMAT}">', COLUMNS]
    split = ["SNP_ID\tGENE\tLOF\tREVEL_SCORE\tCADD_PHRED\tCSQ\tTRANSCRIPT\tMANE_SELECT\tCANONICAL\tBIOTYPE"]
    splice = ["##fileformat=VCFv4.2", '##INFO=<ID=SpliceAI,Number=.,Type=String,Description="Synthetic scores">', COLUMNS]
    annotations = {}
    alleles = {}
    orders = list(permutations(range(3)))
    # Each triple is MANE, canonical and biotype. Gene A has competing MANE
    # records, B has canonical ties, and C has a noncoding MANE decoy.
    coding = "protein_coding"
    genes = {
        "A": [("", "YES", coding), ("NM_001.1", "", coding), ("NM_002.2", "YES", coding)],
        "B": [(".", "YES", coding), ("NA", "YES", coding), ("", "", coding)],
        "C": [("NM_003.1", "YES", "lncRNA"), ("", "YES", coding), ("", "", coding)],
        "D": [("", "", coding), ("", "YES", "lncRNA"), ("", "", "lncRNA")],
        "E": [("NM_004.1", "", coding), ("", "", coding), ("", "", coding)],
    }
    terms = ["missense_variant&splice_region_variant", "synonymous_variant", "intron_variant"]
    for row in range(1, 49):
        pos = str(1000 + row)
        alts = ("C", "G") if row % 3 else ("T",)
        csq = []
        for allele, alt in enumerate(alts, 1):
            vid = f"1:{pos}:A:{alt}"
            alleles[row, allele] = vid
            # A matching neutral SpliceAI v1 call lets the authors' CLI run.
            splice.append(f"1\t{pos}\t.\tA\t{alt}\t.\tPASS\tSpliceAI={alt}|A.1|0|0|0|0|0|0|0|0")
            for j in orders[(row + allele) % len(orders)]:
                for gene, records in genes.items():
                    mane, canon, biotype = records[j]
                    symbol = f"{gene}.{j + 1}"
                    tx = f"TX{gene}{j}.{allele}"
                    raw = "|".join((alt, terms[j], symbol, "Transcript", tx, biotype, str(allele), canon, mane))
                    csq.append(raw)
                    annotations[row, len(csq)] = raw
                    split.append("\t".join((vid, symbol, ".", ".", ".", terms[j], tx, mane or ".", canon or ".", biotype)))
        vcf.append(f"1\t{pos}\t.\tA\t{','.join(alts)}\t.\tPASS\tCSQ={','.join(csq)}")
    for name, lines in (("annotated.vcf", vcf), ("vep.tsv", split), ("splice.vcf", splice)):
        (folder / name).write_bytes(("\n".join(lines) + "\n").encode())
    return alleles, annotations


def run(cmd, folder):
    proc = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, timeout=120)
    if proc.returncode:
        detail = (proc.stderr or proc.stdout)[-1000:]
        raise ValueError(f"Command exited {proc.returncode}. {detail}")


def compare(folder, alleles, annotations):
    expected, observed = {}, {}
    with gzip.open(folder / "groups.long.tsv.gz", "rt", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = row["ID"], row["GENE"]
            if key in expected or row["BIOTYPE"] != "protein_coding":
                raise ValueError(f"Unexpected BRaVa transcript grouping for {key}")
            expected[key] = row["TRANSCRIPT"], row["CSQ"]
    if set(expected) != {(vid, gene) for vid in alleles.values() for gene in "ABCE"}:
        raise ValueError("Unexpected eligible group population in the original program")
    with (folder / "native/selected.tsv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            index = int(row["input_row"]), int(row["annotation_index"])
            raw = annotations[index]
            alt, term, gene, _, tx, biotype, allele, _, _ = raw.split("|")
            if (row["raw_CSQ"] != raw or biotype != "protein_coding" or
                    (row["ALT"], row["allele_number"], row["Gene"], row["Feature"], row["Consequence"]) !=
                    (alt, allele, gene, tx, term)):
                raise ValueError(f"Original CSQ identity changed at {index}")
            key = alleles[index[0], int(allele)], gene.split(".")[0]
            if key in observed or expected.get(key) != (tx, term):
                raise ValueError(f"Unexpected transcript at {key} with source annotation {index}")
            observed[key] = tx, term
    if observed != expected:
        raise ValueError(f"Missing BRaVa transcript groups: {sorted(expected.keys() - observed.keys())[:5]}")
    # Avoid hashing the timestamped gzip envelope.
    canonical = json.dumps(sorted(expected.items()), separators=(",", ":")).encode()
    return dict(input_rows=len({k[0] for k in alleles}), alternate_alleles=len(alleles),
                input_annotations=len(annotations), selected=len(observed), selected_sha256=hashlib.sha256(canonical).hexdigest(),
                identical_transcript_and_consequence_by_allele_gene=True, source_annotation_indices_verified=True,
                downstream_classification_compared=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "script", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("Choose a new report path")
    java = str(Path(args.java).resolve()) if Path(args.java).is_file() else args.java
    jar, script = args.jar.resolve(), args.script.resolve()
    if digest(script) != SCRIPT_SHA256:
        raise ValueError(f"Supply the unmodified script from {SOURCE}")
    result = dict(source=SOURCE, script_sha256=SCRIPT_SHA256, jar_sha256=digest(jar), verifier_sha256=digest(Path(__file__)))
    with tempfile.TemporaryDirectory(prefix="vep-brava-") as name:
        folder = Path(name)
        alleles, annotations = fixture(folder)
        files = ["annotated.vcf", "vep.tsv", "splice.vcf"]
        result["fixtures"] = {f: digest(folder / f) for f in files}
        run([sys.executable, "-B", str(script), "--vep", "vep.tsv", "--spliceai", "splice.vcf", "--out_file", "groups"], folder)
        run([java, "-jar", str(jar), "vep-tools", "--select", "brava", "--input", "annotated.vcf",
             "--out", "native"], folder)
        if any(digest(folder / f) != result["fixtures"][f] for f in files):
            raise ValueError("Synthetic control input changed during execution")
        result.update(compare(folder, alleles, annotations))
    if digest(script) != SCRIPT_SHA256 or digest(jar) != result["jar_sha256"]:
        raise ValueError("Program changed during verification")
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"Verified {result['selected']} transcript choices across {result['alternate_alleles']} alternate alleles.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Missing {exc.filename}. Supply Python, Java, the JAR and the pinned BRaVa script.", file=sys.stderr)
        sys.exit(3)
    except (OSError, KeyError, ValueError, csv.Error, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc}. Check the inputs and transcript choices, then use a new report path.", file=sys.stderr)
        sys.exit(2)
