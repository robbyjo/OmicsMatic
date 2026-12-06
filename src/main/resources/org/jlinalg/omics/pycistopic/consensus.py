"""Thin command-line adapter to pycisTopic.iterative_peak_calling.get_consensus_peaks."""
import csv
import hashlib
import json
from pathlib import Path
import sys

PEAK_FIELDS = ["Chromosome", "Start", "End", "Name", "Score", "Strand", "FC_summit", "-log10_pval", "-log10_qval", "Summit"]


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as data:
        for chunk in iter(lambda: data.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def chromosome_ranges(path, pd, pr):
    table = pd.read_csv(path, sep="\t", header=None, dtype={0: str}, keep_default_na=False, comment="#")
    if table.shape[1] == 2:
        table.columns = ["Chromosome", "End"]
        table.insert(1, "Start", 0)
    elif table.shape[1] == 3:
        table.columns = ["Chromosome", "Start", "End"]
    else:
        raise ValueError("Chromosome sizes must contain chromosome and length, or chromosome, zero start and end")
    for name in ("Start", "End"):
        if not pd.api.types.is_integer_dtype(table[name]):
            raise ValueError("Chromosome bounds must be integer positions")
    if table.empty or table["Chromosome"].duplicated().any() or (table["Chromosome"] == "").any():
        raise ValueError("Chromosome names must be nonempty and unique")
    if (table["Start"] != 0).any() or (table["End"] <= 0).any():
        raise ValueError("Genome sizes must describe full chromosomes with positive length")
    return pr.PyRanges(table), set(table["Chromosome"])


def group_inputs(manifest):
    groups = {}
    with manifest.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if rows.fieldnames != ["group", "narrowpeak"]:
            raise ValueError("Expected the header group, narrowpeak separated by a tab")
        for row in rows:
            group, source = row["group"], row["narrowpeak"]
            if None in row or not group or not source or group in groups:
                raise ValueError(f"Invalid or duplicate group at line {rows.line_num}")
            path = (manifest.parent / source).resolve()
            if not path.is_file():
                raise FileNotFoundError(f"Missing MACS narrowPeak for {group}: {path}")
            groups[group] = path
    if not groups:
        raise ValueError("The group manifest contains no peak files")
    return groups


def run(config, root):
    import numpy as np
    import pandas as pd
    import pyranges as pr
    from importlib.metadata import version
    from pycisTopic.iterative_peak_calling import get_consensus_peaks

    installed = version("pycisTopic")
    if installed != "2.0a0":
        raise ValueError(f"Use the tested pycisTopic 2.0a0 runtime. Detected {installed}")
    chromsizes, chromosomes = chromosome_ranges(config["chromsizes"], pd, pr)
    sources = group_inputs(Path(config["peaks"]))
    fingerprints, records, peaks = {}, [], {}
    for group, path in sources.items():
        fingerprints.setdefault(path, sha(path))
        table = pd.read_csv(path, sep="\t", header=None, dtype={0: str, 3: str, 5: str}, keep_default_na=False,
                            comment="#")
        if table.shape[1] != len(PEAK_FIELDS):
            raise ValueError(f"Group {group} requires ten MACS narrowPeak fields and a called summit")
        table.columns = PEAK_FIELDS
        for field in ("Start", "End", "Summit"):
            if not pd.api.types.is_integer_dtype(table[field]):
                raise ValueError(f"Noninteger {field} in group {group}")
        if (table["Start"] < 0).any() or (table["End"] <= table["Start"]).any():
            raise ValueError(f"Invalid BED interval in group {group}")
        if (table["Summit"] < 0).any() or (table["Summit"] >= table["End"] - table["Start"]).any():
            raise ValueError(f"Supply called summit offsets inside every peak for group {group}")
        if not set(table["Chromosome"]).issubset(chromosomes):
            raise ValueError(f"Group {group} contains chromosomes missing from the supplied genome sizes")
        for field in ("Score", "FC_summit", "-log10_pval", "-log10_qval"):
            table[field] = pd.to_numeric(table[field], errors="raise")
            if not np.isfinite(table[field]).all():
                raise ValueError(f"Nonfinite {field} in group {group}")
        records.append({"group": group, "peaks": len(table), "input_sha256": fingerprints[path]})
        peaks[group] = pr.PyRanges(table)
    result = get_consensus_peaks(narrow_peaks_dict=peaks, peak_half_width=config["half_width"], chromsizes=chromsizes,
                                 path_to_blacklist=config.get("blacklist"))
    for path, original in fingerprints.items():
        if sha(path) != original:
            raise ValueError(f"Peak file changed during analysis: {path}")
    table = result.df
    destination = root / "results"
    destination.mkdir(exist_ok=True)
    if table.empty:
        raise ValueError("No consensus peaks were returned. Check chromosome names, peak files and the blacklist")
    bed = table[["Chromosome", "Start", "End"]]
    bed.to_csv(destination / "consensus.bed", mode="x", sep="\t", header=False, index=False)
    table.to_csv(destination / "consensus.tsv", mode="x", sep="\t", index=False)
    report = {"operation": "consensus", "pycistopic_version": installed, "half_width": config["half_width"],
              "group_inputs": records, "consensus_peaks": len(table), "peak_columns": list(table.columns)}
    with (destination / "summary.json").open("x", encoding="utf8") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    request = Path(sys.argv[1]).resolve()
    try:
        run(json.loads(request.read_bytes()), request.parent)
    except (ImportError, FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. Supply a readable input and an installed pycisTopic 2.0a0 Python runtime: {exc}", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}", file=sys.stderr)
        sys.exit(2)
