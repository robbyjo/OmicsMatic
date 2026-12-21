"""Compare missense-votes with public gnomAD, VEP and PRKCI annotations."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

PINS = Path(__file__).with_name("references.json")
KEY = ("chrom", "pos", "genomic_ref", "genomic_alt", "gene")
FIELDS = (*KEY, "consequence", "SIFT", "PolyPhen", "LoF", "transcript")
TRUNCATING = {"splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant"}
ALTERING = {"missense_variant", "inframe_deletion", "inframe_insertion", "stop_lost",
            "start_lost", "protein_altering_variant"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames),
                f"Missing or repeated column in {path.name}")
        for row in reader:
            require(None not in row and None not in row.values(), f"{path.name} line {reader.line_num} has wrong width")
            yield row


def distribution(counts):
    return {str(i): counts[i] for i in range(4)}


def project_ldlr(source, output):
    """Keep every VEP transcript, including neighboring genes and noncoding consequences."""
    variants = json.loads(source.read_bytes())
    with output.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for variant in variants:
            ref, alt = variant["allele_string"].split("/")
            require(variant["assembly_name"] == "GRCh37" and variant["strand"] == 1
                    and variant["start"] == variant["end"] and len(ref) == len(alt) == 1,
                    "Expected forward-strand GRCh37 SNVs")
            for tc in variant.get("transcript_consequences", []):
                gene = tc.get("gene_id") or tc["gene_symbol"]
                # The VEP response provides predictions, without a LOFTEE assignment.
                writer.writerow([variant["seq_region_name"], variant["start"], ref, alt, gene,
                                 "&".join(tc["consequence_terms"]), tc.get("sift_prediction", ""),
                                 tc.get("polyphen_prediction", ""), "", tc["transcript_id"]])


def classify(row):
    # Independently apply the public P204 annotation rules to each transcript.
    terms = set(row["consequence"].split("&"))
    if row["LoF"] == "HC" and not terms.isdisjoint(TRUNCATING):
        return 3
    if terms.isdisjoint(ALTERING):
        return 0
    sift = row["SIFT"].partition("(")[0]
    polyphen = row["PolyPhen"].partition("(")[0]
    if sift in {"tolerated", "tolerated_low_confidence"} and polyphen == "benign":
        return 1
    if (sift in {"deleterious", "deleterious_low_confidence"}
            and polyphen in {"possibly_damaging", "probably_damaging"}):
        return 2
    return 0


def compare_rows(source, dest):
    result = dest / "rows.tsv"
    require(result.is_file(), f"{dest.name} did not write rows.tsv")
    for line, (row, observed) in enumerate(zip(table(source), table(result), strict=True), 2):
        require(observed["source_line"] == str(line), f"{dest.name} source order differs at line {line}")
        require(all(row[k] == observed[k] for k in ("chrom", "pos", "transcript")),
                f"{dest.name} transcript or position differs at line {line}")
        allele_keys = ("genomic_ref", "genomic_alt", "gene") if "gene" in row else ("ref", "alt")
        require(all(row[k] == observed[k] for k in allele_keys), f"{dest.name} allele differs at line {line}")
        yield line, row, observed


def verify_coast(source, dest, build, count):
    groups = defaultdict(list)
    classes = Counter()
    for line, row, observed in compare_rows(source, dest):
        code = classify(row)
        if "anno" in row:
            require(row["anno"] == str(code), f"P204 reference classification differs at line {line}")
        require(observed["anno"] == str(code), f"{dest.name} row classification differs at line {line}")
        groups[tuple(row[k] for k in KEY)].append(code)
        classes[code] += 1
    require(classes.total() == count, f"Unexpected {dest.name} source count")
    mask_path = dest / "masks.tsv"
    require(mask_path.is_file(), f"{dest.name} did not write masks.tsv")
    masks = Counter()
    tied = mixed = 0
    for result in table(mask_path):
        key = tuple(result[k] for k in KEY)
        require(key in groups, f"Repeated or unexpected {dest.name} mask {key}")
        values = groups.pop(key)
        top = max(values)
        ties = values.count(top)
        got = tuple(result[k] for k in ("anno", "transcripts", "top_ties"))
        require(got == (str(top), str(len(values)), str(ties)), f"{dest.name} mask mismatch at {key}")
        masks[top] += 1
        tied += ties > 1
        mixed += min(values) != top
    require(not groups, f"Missing {len(groups)} {dest.name} masks")
    return dict(build=build, rows=classes.total(), masks=masks.total(), anno=distribution(classes),
                mask_anno=distribution(masks), tied_masks=tied, mixed_masks=mixed)


def verify_tally(source, dest, build, sift_max, polyphen_min):
    counts = {name: Counter() for name in ("positive", "unknown", "max_positive")}
    alpha = {"likely_pathogenic": True, "likely_benign": False, "ambiguous": None, "-": None}
    alleles = set()
    for line, row, observed in compare_rows(source, dest):
        allele = tuple(row[k] for k in ("chrom", "pos", "ref", "alt"))
        require(row["genome_build"] == build and allele not in alleles, f"Check P222 allele at line {line}")
        alleles.add(allele)
        votes = (None if row["sift"] == "-" else Decimal(row["sift"]) <= Decimal(sift_max),
                 None if row["polyphen"] == "-" else Decimal(row["polyphen"]) >= Decimal(polyphen_min),
                 alpha[row["alphamissense_class"]])
        for key, vote in zip(("sift_vote", "polyphen_vote", "alphamissense_vote"), votes):
            require(observed[key] == str(-1 if vote is None else int(vote)),
                    f"{dest.name} {key} differs at line {line}")
        expected = {"positive": votes.count(True), "unknown": votes.count(None),
                    "max_positive": len(votes) - votes.count(False)}
        for field, value in expected.items():
            require(observed[field] == str(value), f"{dest.name} {field} differs at line {line}")
            counts[field][value] += 1
    require(len(alleles) == 49, "Unexpected P222 allele count")
    return dict(build=build, rows=len(alleles), sift_max=sift_max, polyphen_min=polyphen_min,
                **{name: distribution(counter) for name, counter in counts.items()})


def verify(args):
    refs = args.refs.resolve()
    jar = args.jar.resolve()
    pins = json.loads(PINS.read_bytes())
    inputs = {name: sha(refs / name) for name in ("P204.tsv", "LDLR.json", "P222.tsv")}
    for name, digest in inputs.items():
        require(pins[name]["sha256"] == digest, f"{name} checksum differs. Restore the pinned reference.")
    report = dict(jar_sha256=sha(jar), pins_sha256=sha(PINS), inputs=inputs, cases={})
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        ldlr = root / "ldlr-transcripts.tsv"
        project_ldlr(refs / "LDLR.json", ldlr)

        def run(name, method, source, build, *options):
            dest = root / name
            command = [args.java, "-jar", jar, "missense-votes", method, "--input", source,
                       "--build", build, *options, "--out", dest]
            subprocess.run(command, cwd=root, check=True)
            return dest

        for name, source, build, rows in (("P204", refs / "P204.tsv", "GRCh38", 21183),
                                          ("LDLR", ldlr, "GRCh37", 4195)):
            dest = run(name, "coast", source, build)
            report["cases"][name] = verify_coast(source, dest, build, rows)
        source = refs / "P222.tsv"
        for name, sift, polyphen in (("P222", "0.05", "0.85"), ("sensitivity", "0.049", "0.95")):
            dest = run(name, "tally", source, "GRCh38", "--sift-max", sift, "--polyphen-min", polyphen)
            report["cases"][name] = verify_tally(source, dest, "GRCh38", sift, polyphen)
    report["status"] = "PASS"
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", required=True, type=Path)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists() or not args.out.parent.is_dir():
        parser.error("Choose a new JSON file in an existing directory for --out.")
    if Path(args.java).is_file():
        args.java = str(Path(args.java).resolve())
    try:
        report = verify(args)
        with args.out.open("x", encoding="utf-8") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    except FileNotFoundError as exc:
        print(f"SKIP3: {exc}. Supply Java, the packaged JAR and all pinned files.", file=sys.stderr)
        return 3
    except subprocess.CalledProcessError as exc:
        code = 3 if exc.returncode == 3 else 2
        print(f"Java exited with {exc.returncode}. Review its messages and retry with the required inputs.",
              file=sys.stderr)
        return code
    except (OSError, ValueError, KeyError, ArithmeticError) as exc:
        print(f"FAIL2: {exc}. Check reference versions and the packaged commands.", file=sys.stderr)
        return 2
    print(f"Verified all four cases. See {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
