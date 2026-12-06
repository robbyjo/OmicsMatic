"""Reconcile the two public EGA metadata catalogs cited by Law et al. (P169)."""

import argparse
import collections
import concurrent.futures
import json
import socket
import time
import urllib.error
import urllib.request
from pathlib import Path


API = "https://metadata.ega-archive.org"
DATASETS = ("EGAD50000000295", "EGAD50000000296")


def fetch(path):
    url = f"{API}/{path}"
    request = urllib.request.Request(url, headers={"Accept": "application/json"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=45) as response:
                return json.load(response)
        except urllib.error.HTTPError as exc:
            if exc.code not in {429, 500, 502, 503, 504} or attempt == 3:
                raise
            delay = exc.headers.get("Retry-After", "")
            time.sleep(int(delay) if delay.isdecimal() else 2**attempt)
        except (urllib.error.URLError, socket.timeout):
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def by_accession(records):
    items = {row["accession_id"]: row for row in records}
    if len(records) != len(items):
        raise ValueError("Duplicate EGA accession in a source collection")
    return items


def complete_read_sets(files, samples, experiments, designs, pool):
    """Collect complete line/design FASTQs, including the corresponding ChIP input."""
    reads = sorted(k for k, v in files.items() if v["extension"] == "fastq.gz")
    paths = [f"files/{a}/{rel}" for a in reads for rel in ("samples", "experiments")]
    answers = iter(pool.map(fetch, paths))
    grouped = collections.defaultdict(list)
    for accession in reads:
        linked_samples = by_accession(next(answers))
        linked_experiments = by_accession(next(answers))
        if len(linked_samples) != 1 or len(linked_experiments) != 1:
            raise ValueError(f"{accession}: FASTQ sample or assay is ambiguous")
        cell = samples[next(iter(linked_samples))]
        experiment = next(iter(linked_experiments))
        grouped[cell, experiment].append(accession)
    controls = [
        k for k, v in experiments.items() if v["design_description"] == "Input ChIP-seq"
    ]
    is_chip = any(v["library_strategy"] == "ChIP-Seq" for v in experiments.values())
    if len(controls) != int(is_chip):
        raise ValueError("Expected one matched input design for ChIP only")
    candidates = {}
    for (cell, exp), records in grouped.items():
        design = designs[exp]
        files_per_run = {"SINGLE": 1, "PAIRED": 2}[design["layout"]]
        if len(records) != design["run_counts_by_cell_line"][cell] * files_per_run:
            raise ValueError(
                f"{exp} {cell}: FASTQ and run counts differ for the layout"
            )
        if exp in controls:
            continue
        control_records = grouped[cell, controls[0]] if controls else []
        size = sum(files[x]["filesize"] for x in records + control_records)
        candidates[cell, design["design"]] = {
            "cell_line": cell,
            "design": design["design"],
            "experiment": exp,
            "total_fastq_bytes": size,
            "target_runs": design["run_counts_by_cell_line"][cell],
            "input_control_runs": designs[controls[0]]["run_counts_by_cell_line"][cell]
            if controls
            else 0,
            "target_fastq_accessions": records,
            "input_control_fastq_accessions": control_records,
        }
    return candidates


def bed_identities(files):
    result = {}
    for key, item in sorted(files.items()):
        if item["extension"] != "bed":
            continue
        digest = item["unencrypted_checksum"]
        if item["unencrypted_checksum_type"] != "SHA256" or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
            raise ValueError(f"{key}: expected a public SHA-256 for the unencrypted original BED")
        result[key] = {"bytes": item["filesize"], "unencrypted_sha256": digest}
    return result


def dataset(accession, pool):
    base = f"datasets/{accession}"
    metadata = fetch(base)
    endpoints = ["studies", "samples", "experiments", "runs", "files", "analyses"]
    studies, samples, experiments, runs, files, analyses = (
        by_accession(rows)
        for rows in pool.map(fetch, [f"{base}/{n}" for n in endpoints])
    )
    if metadata["accession_id"] != accession or len(samples) != metadata["num_samples"]:
        raise ValueError(f"{accession}: dataset identity or sample count differs")
    sample_names = {a: s["subject_id"] for a, s in samples.items()}
    if len(set(sample_names.values())) != len(samples):
        raise ValueError(f"{accession}: cell-line names are ambiguous")
    observed_runs = {}
    designs = {}
    for key, rows in zip(
        sorted(experiments),
        pool.map(fetch, [f"experiments/{x}/runs" for x in sorted(experiments)]),
    ):
        experiment_runs = by_accession(rows)
        if observed_runs.keys() & experiment_runs.keys():
            raise ValueError(f"{accession}: a run belongs to multiple designs")
        observed_runs.update(experiment_runs)
        counts = collections.Counter(
            sample_names[r["sample_accession_id"]] for r in rows
        )
        design = experiments[key]
        if design["study_accession_id"] not in studies:
            raise ValueError(f"{key}: experiment study differs from dataset study")
        designs[key] = {
            "design": design["design_description"],
            "layout": design["library_layout"],
            "platform_model": design["model"],
            "run_counts_by_cell_line": dict(sorted(counts.items())),
        }
    if observed_runs != runs:
        raise ValueError(f"{accession}: experiment run union differs from dataset runs")
    formats = {}
    bed_ids = []
    for key, item in sorted(files.items()):
        stats = formats.setdefault(item["extension"], {"files": 0, "bytes": 0})
        stats["files"] += 1
        stats["bytes"] += item["filesize"]
        if item["extension"] == "bed":
            bed_ids.append(key)
    if not bed_ids:
        raise ValueError(f"{accession}: published BED files absent")
    # The API can return dataset-wide sample lists for individual processed files.
    # Query both relationships for every BED before asserting a cell-line/mark match.
    paths = [f"files/{a}/{rel}" for a in bed_ids for rel in ("samples", "experiments")]
    answers = iter(pool.map(fetch, paths))
    groups = collections.defaultdict(list)
    for bed_id in bed_ids:
        linked_samples = sorted(sample_names[a] for a in by_accession(next(answers)))
        linked_experiments = sorted(by_accession(next(answers)))
        if set(linked_experiments) - experiments.keys():
            raise ValueError(f"{bed_id}: unexpected experiment")
        groups[tuple(linked_samples), tuple(linked_experiments)].append(bed_id)
    candidates = complete_read_sets(files, sample_names, experiments, designs, pool)
    record = {
        "title": metadata["title"],
        "source": f"{API}/{base}",
        "studies": {k: v["title"] for k, v in sorted(studies.items())},
        "access_type": metadata["access_type"],
        "policy": metadata["policy_accession_id"],
        "release_date": metadata["released_date"],
        "samples": {s["subject_id"]: s["phenotype"] for s in samples.values()},
        "experiments": designs,
        "runs": len(runs),
        "files": len(files),
        "file_formats": formats,
        "bed_files": bed_identities(files),
        "analyses": {
            k: {
                "title": v["title"],
                "description": v["description"].splitlines(),
                "genome": v["genome"],
            }
            for k, v in analyses.items()
        },
        "smallest_complete_fastq_set": min(
            candidates.values(), key=lambda r: r["total_fastq_bytes"]
        ),
        "bed_file_relationships": [
            {"cell_lines": lines, "experiments": exps, "bed_accessions": ids}
            for (lines, exps), ids in sorted(groups.items())
        ],
    }
    return record, candidates


def matched_ctcf_atac(chip, atac):
    by_ctcf = {
        cell: row for (cell, design), row in chip.items() if design == "CTCF ChIP-seq"
    }
    by_atac = {
        cell: row for (cell, design), row in atac.items() if design == "ATAC-seq"
    }
    totals = {
        cell: by_ctcf[cell]["total_fastq_bytes"] + by_atac[cell]["total_fastq_bytes"]
        for cell in sorted(by_ctcf.keys() & by_atac.keys())
    }
    if not totals:
        raise ValueError("No shared cell line with both complete CTCF and ATAC designs")
    cell = min(totals, key=totals.get)
    return {
        "total_fastq_bytes_by_cell_line": totals,
        "cell_line": cell,
        "total_fastq_bytes": totals[cell],
        "ctcf_with_input": by_ctcf[cell],
        "atac": by_atac[cell],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, required=True, help="New metadata JSON file"
    )
    args = parser.parse_args()
    if args.out.exists():
        parser.error(f"output already exists: {args.out}")
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        chip, chip_sets = dataset(DATASETS[0], pool)
        atac, atac_sets = dataset(DATASETS[1], pool)
    record = {
        "paper_id": "P169",
        "doi": "10.1038/s41588-024-01900-w",
        "pmid": "39284974",
        "scope": "Public EGA study, experiment, run, file and analysis metadata",
        "datasets": {DATASETS[0]: chip, DATASETS[1]: atac},
        "smallest_matched_ctcf_input_and_atac": matched_ctcf_atac(chip_sets, atac_sets),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8", newline="\n") as handle:
        handle.write(
            json.dumps(record, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
        )


if __name__ == "__main__":
    main()
