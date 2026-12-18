# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the two P054 callers' independent output, the package and the study table."""
import argparse
import csv
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
TABLES = ["counts.tsv", "types.tsv", "rrna-hits.tsv", "trna-hits.tsv"]
AMINO = set("Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split())


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as file:
        h = sha256()
        for part in iter(lambda: file.read(1048576), b""):
            h.update(part)
        return h.hexdigest()


def amino(t):
    return {"Ile2": "Ile", "fMet": "Met", "iMet": "Met"}.get(t, t if t in AMINO else "NA")


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(file, records):
    with file.open(encoding="utf8", newline="") as f:
        lines = list(csv.reader(f, delimiter="\t"))
    check(lines[1:] == [[str(value) for value in row] for row in records], f"Different rows in {file}")


def independently_count(original, result):
    rrna, trna = [], []
    for line in (original / "rrna.gff").read_text().splitlines():
        if line.startswith("#"):
            continue
        contig, source, feature, start, end, score, strand, phase, attributes = line.split("\t")
        check(source == "barrnap:0.9" and feature == "rRNA", "Unexpected barrnap row")
        kind = re.search(r"Name=(5S|16S|23S)_rRNA", attributes)[1]
        rrna.append([contig, start, end, strand, kind, str("partial" in attributes.lower()).lower(), score])
    check(len(rrna) > 0, "Expected P054 rRNA features")
    compare(result / "rrna-hits.tsv", rrna)
    all_calls, active = Counter(), Counter()
    for line in (original / "trna.tsv").read_text().splitlines()[3:]:
        contig, number, start, end, kind, anticodon, first, last, score, note = line.split("\t")
        start, end = int(start), int(end)
        trna.append([contig.strip(), min(start, end), max(start, end), "+" if start < end else "-",
                     kind, anticodon, score, note, str(note == "pseudo").lower(), amino(kind)])
        all_calls[kind] += 1
        if note != "pseudo":
            active[kind] += 1
    check(len(trna) > 0, "Expected P054 tRNA calls")
    compare(result / "trna-hits.tsv", trna)
    compare(result / "types.tsv", [[t, all_calls[t], active[t], amino(t)] for t in sorted(all_calls)])
    expected = {}
    for t in ("5S", "16S", "23S"):
        expected["barrnap_" + t] = sum(row[4] == t for row in rrna)
        expected["partial_" + t] = sum(row[4:6] == [t, "true"] for row in rrna)
    expected.update(trna_calls=len(trna), pseudo=len(trna) - sum(active.values()),
                    distinct_types=len(all_calls), types_without_undet=len(set(all_calls) - {"Undet"}),
                    non_pseudo_types=len(active), non_pseudo_types_without_undet=len(set(active) - {"Undet"}),
                    non_pseudo_amino_acids=len({amino(t) for t in active} & AMINO))
    check(read(result / "counts.tsv") == [{k: str(v) for k, v in expected.items()}], "Unexpected counts")
    return expected


def check_archive(directory, original, source):
    check(digest(original / "input.fa") == source["fasta_sha256"], "Wrong assembly")
    for table in ("trna.tsv", "rrna.gff"):
        check(digest(original / table) == digest(directory / table), f"Caller mismatch for {table}")
    for folder in (original, directory):
        r = (folder / "barrnap.log").read_text()
        t = (folder / "tRNAscan-SE.log").read_text()
        check("This is barrnap 0.9" in r and "/arc.hmm" in r and "[barrnap] Done." in r, "Check barrnap")
        check("tRNAscan-SE v.2.0.9" in t and re.search(r"Search Mode:\s+Archaeal", t), "Check tRNAscan-SE")


def completed(directory):
    status = json.loads((directory / "analysis-status.json").read_text())
    check(status == {"status": "completed", "exit_code": 0}, f"Inspect {directory}/WARNINGS.md")


def verify(args):
    sources = json.loads((HERE / "sources.json").read_text())
    check(digest(args.study) == sources["comparison"]["sha256"], "Wrong published table")
    study = read(args.study)
    check(len(study) == 19253 and len(sources["assemblies"]) == 5, "Wrong comparison set")
    checks = {}
    for accession, source in sources["assemblies"].items():
        original = args.direct / accession
        published, = [r for r in study if r["bin"] == source["bin"]]
        expected = source["publication"]
        check(all(int(published[k]) == v for k, v in expected.items()), "Study mismatch")
        fasta = original / "input.fa"
        check(digest(fasta) == source["fasta_sha256"], f"Wrong FASTA for {accession}")
        imported = args.scratch / accession
        imported.parent.mkdir(exist_ok=True, parents=True)
        subprocess.run([args.java, "-jar", args.jar, "archaeal-rna", "count", "--genome", fasta,
                        "--rrna", original / "rrna.gff", "--trna", original / "trna.tsv",
                        "--out", imported, "--no-log", "--no-config"], check=True)
        completed(imported)
        counts = independently_count(original, imported)
        if args.runs:
            result = args.runs / accession
            completed(result)
            check_archive(result, original, source)
            for t in TABLES:
                check(digest(result / t) == digest(imported / t), f"Different import of {t}")
        differences = {k: [v, expected[k]] for k, v in {**source["deposited"], **counts}.items()
                       if k in expected and v != expected[k]}
        options = ("distinct_types", "types_without_undet", "non_pseudo_types",
                   "non_pseudo_types_without_undet", "non_pseudo_amino_acids")
        checks[accession] = dict(counts=counts, observed_vs_publication=differences,
                                 published_uniq_trna_arc=expected["uniq_trna_arc"],
                                 matching_metrics=[k for k in options if counts[k] == expected["uniq_trna_arc"]],
                                 raw={t: digest(original / t) for t in ["rrna.gff", "trna.tsv"]},
                                 summaries={t: digest(imported / t) for t in TABLES})
        if differences:
            print("WARNING.", accession, "observed vs published", differences)
    report = dict(status="verified", jar_sha256=digest(args.jar), verifier_sha256=digest(Path(__file__)),
                  sources_sha256=digest(HERE / "sources.json"), installer_sha256=digest(HERE / "install.py"),
                  compared_runs=bool(args.runs), comparisons=checks)
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print("Verified five imported tables for each caller. Compared packaged runs:", bool(args.runs))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "study", "direct", "scratch", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--runs", type=Path, help="Compare a separate complete set of packaged Linux run outputs")
    try:
        verify(p.parse_args())
    except FileNotFoundError as exc:
        p.exit(3, f"SKIP3. Supply required inputs and Java. {exc}\n")
    except (OSError, KeyError, ValueError, TypeError, IndexError, subprocess.SubprocessError) as exc:
        p.exit(2, f"FAIL2. {exc}. Inspect inputs, caller logs and WARNINGS.md. Use fresh output paths.\n")
