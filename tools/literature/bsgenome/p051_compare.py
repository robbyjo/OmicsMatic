"""Compare every P051 peak identifier, strand, genomic interval and reference base."""
import argparse
import csv
import gzip
import hashlib
from itertools import zip_longest
import json
from pathlib import Path

HEADER = ["name", "chrom", "start", "end", "strand"]


def fasta(path):
    with gzip.open(path, "rt", encoding="ascii") as stream:
        label, parts = None, []
        for line in stream:
            if line.startswith(">"):
                if label is not None:
                    yield label, "".join(parts)
                label, parts = line[1:].rstrip(), []
            else:
                if label is None:
                    raise ValueError("Sequence before the first FASTA header")
                parts.append(line.rstrip())
        if label is not None:
            yield label, "".join(parts)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(study, native, jar, literal_error):
    expected = json.loads((study / "P051-ORIGINAL.json").read_text())
    original = study / "original-mapped.fa.gz"
    mapped, literal = study / "mapped-ranges.tsv", study / "literal-ranges.tsv"
    rows = bases = unmapped = 0
    with native.open(encoding="ascii") as converted, mapped.open(encoding="ascii") as m, literal.open(encoding="ascii") as l:
        actual_rows, mapped_rows, literal_rows = [csv.reader(s, delimiter="\t") for s in (converted, m, l)]
        if next(actual_rows) != HEADER + ["sequence"] or next(mapped_rows) != HEADER or next(literal_rows) != HEADER:
            raise ValueError("Unexpected table header")
        for native_row, reference_row, literal_row, ref_sequence in zip_longest(actual_rows, mapped_rows, literal_rows, fasta(original)):
            if any(x is None for x in (native_row, reference_row, literal_row, ref_sequence)):
                raise ValueError("The original and native row counts differ")
            if native_row[:-1] != reference_row or (native_row[0], native_row[-1]) != ref_sequence:
                raise ValueError("Coordinates or bases disagree on row " + str(rows + 1))
            if literal_row[:1] + literal_row[2:] != reference_row[:1] + reference_row[2:]:
                raise ValueError("A name, coordinate or strand was changed during alias translation")
            seq = native_row[-1]
            if len(seq) != int(native_row[3]) - int(native_row[2]) + 1:
                raise ValueError("Returned width differs from the published interval")
            unmapped += literal_row[1] != reference_row[1]
            rows += 1
            bases += len(seq)
    warning = literal_error.read_text().strip()
    if rows != expected["study_atac_peaks"] or bases != expected["bases"] or unmapped != expected["alias_rows"]:
        raise ValueError("Aggregate counts disagree with the original package")
    if "FAIL2" not in warning or not any(alias in warning for alias in expected["aliases"]):
        raise ValueError("Native literal-coordinate failure was not established")
    return dict(paper="P051", accession="GSE266930", reference="BSgenome.Mmusculus.UCSC.mm10 1.4.3",
                original_BSgenome=expected["BSgenome"], jar_sha256=digest(jar),
                verified_peak_ids_and_intervals=rows, verified_sequence_bases=bases,
                all_sequences_match_original=True, literal_rows=rows - unmapped, explicitly_aliased_rows=unmapped,
                aliases=expected["aliases"], input_strand=expected["input_strand"],
                unmodified_input=dict(original=expected["unmodified_input_error"], native=warning, results_admitted=False),
                checksums=dict(original_mapped_fasta_gzip=digest(original), native_mapped_tsv=digest(native),
                               mapped_ranges=digest(mapped), literal_ranges=digest(literal)),
                study_scope="Sequence extraction for all deposited ATAC peaks. Motif enrichment and chromVAR scores require their downstream inputs and analysis.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("study", "native", "jar", "literal_error", "receipt"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    r = compare(args.study, args.native, args.jar, args.literal_error)
    args.receipt.write_text(json.dumps(r, indent=2) + "\n", encoding="utf-8")
