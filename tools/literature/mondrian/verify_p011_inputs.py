"""Verify P011's four-run input crosswalk against ENA, NCBI and the released support table."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

LIBRARIES = dict(zip(
    ("SRR39951680", "SRR39951681", "SRR39951682", "SRR39951683"),
    ("COLO320DM_1month_sgFANCM", "COLO320DM_2month_RP2119", "COLO320DM_2month_DMSO", "COLO320DM_T0")
))


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def keyed(path, key, delimiter):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter=delimiter))
    result = {r[key]: r for r in rows}
    assert len(rows) == len(result)
    return result


def verify(ena_path, sra_path, support_path, result, jar):
    ena = keyed(ena_path, "run_accession", "\t")
    sra = keyed(sra_path, "Run", ",")
    got = keyed(result / "four-library-inputs.tsv", "run_accession", "\t")
    published = Counter()
    opener = gzip.open if support_path.suffix == ".gz" else open
    with opener(support_path, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            published[(row["library"], row["cell_id"])] += 1
    with (result / "cell-support.tsv").open(newline="", encoding="utf-8") as stream:
        roster = list(csv.DictReader(stream, delimiter="\t"))
    assert len(roster) == len(published)
    assert all(LIBRARIES[r["run_accession"]] == r["library"] for r in roster)
    assert {(r["library"], r["cell_id"]): int(r["released_support_rows"]) for r in roster} == published
    assert LIBRARIES.keys() == ena.keys() == sra.keys() == got.keys()
    measured = []
    for run, library in LIBRARIES.items():
        en, sr, out = ena[run], sra[run], got[run]
        assert sr["Consent"] == "public" and not sr["dbgap_study_accession"]
        assert en["study_accession"] == sr["BioProject"] == "PRJNA1505691"
        assert en["sample_alias"] == sr["SampleName"] == out["sample_alias"]
        assert en["experiment_accession"] == sr["Experiment"] == out["experiment"]
        assert en["library_name"] == sr["LibraryName"] == out["submitted_library"]
        assert en["sample_accession"] == sr["BioSample"] == out["biosample"]
        assert en["instrument_model"] == sr["Model"] == out["instrument"]
        assert sr["LibraryLayout"] == en["library_layout"] == "PAIRED"
        assert en["submitted_format"] == "BAM" and en["fastq_ftp"] == out["ena_fastq_ftp"] == ""
        assert en["submitted_ftp"] == out["submitted_ftp"]
        assert en["submitted_ftp"].rsplit("/", 1)[1] == out["bam_filename"]
        assert en["submitted_md5"] == out["bam_md5"] and en["submitted_bytes"] == out["bam_bytes"]
        assert out["released_library"] == library and out["condition"] == library.removeprefix("COLO320DM_")
        assert out["ena_read_count"] == en["read_count"] and out["ena_base_count"] == en["base_count"]
        assert out["sra_bases"] == sr["bases"] and out["sra_spots"] == sr["spots"]
        assert out["sra_spots_with_mates"] == sr["spots_with_mates"]
        cells = [count for (lib, _), count in published.items() if lib == library]
        assert len(cells) == int(out["released_cells"]) and sum(cells) == int(out["released_support_rows"])
        measured.append(dict(run=run, condition=out["condition"], submitted_bam_bytes=int(en["submitted_bytes"]),
                             ncbi_spots=int(sr["spots"]), ncbi_bases=int(sr["bases"]), ena_reads=int(en["read_count"]),
                             ena_bases=int(en["base_count"]), released_cells=len(cells), released_rows=sum(cells)))
    summary = json.loads((result / "summary.json").read_bytes())
    assert summary["submitted_bam_bytes"] == sum(r["submitted_bam_bytes"] for r in measured) == 331802212414
    assert summary["ncbi_spots"] == sum(r["ncbi_spots"] for r in measured) == 3417643459
    assert summary["ncbi_bases"] == sum(r["ncbi_bases"] for r in measured) == 905309141366
    assert summary["released_support_rows"] == sum(published.values()) == 1420302
    assert summary["released_cell_library_pairs"] == len(published) == 3558
    assert summary["runs_with_ena_fastq_links"] == summary["local_bams_md5_verified"] == 0
    assert json.loads((result / "analysis-status.json").read_bytes())["exit_code"] == 0
    return dict(status="PASS", project="PRJNA1505691", jar_sha256=digest(jar), per_run=measured,
                source_sha256=summary["input_sha256"], all_published_cell_row_counts_exact=True,
                fully_downloaded_deposited_bams=0, source_consent="NCBI RunInfo lists public on all four runs.",
                output_sha256={n: digest(result / n) for n in ("four-library-inputs.tsv", "cell-support.tsv", "summary.json")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("ena", "sra", "support", "result", "jar", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    report = verify(args.ena, args.sra, args.support, args.result, args.jar)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
