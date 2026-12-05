"""Compare the normal packaged command with both Souporcell 2.5 stages on a public control."""
import argparse
import collections
import csv
import gzip
import hashlib
import itertools
import json
import re
import subprocess
import tarfile
from pathlib import Path

from prepare_control import prepare


def hash_file(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(args, log, expected=0, stdout=None):
    with log.open("xb") as stderr:
        if stdout is None:
            result = subprocess.run(args, stdout=stderr, stderr=stderr)
        else:
            with stdout.open("xb") as out:
                result = subprocess.run(args, stdout=out, stderr=stderr)
    if result.returncode != expected:
        raise RuntimeError(f"Expected exit {expected}, observed {result.returncode}; inspect {log}")


def original(bin_dir, inputs, dest):
    dest.mkdir()
    ref, alt, cells = [inputs / name for name in ("ref.mtx", "alt.mtx", "barcodes.tsv")]
    likelihood = dest / "clusters_tmp.tsv"
    run([bin_dir / "souporcell", "-k", "4", "-a", alt, "-r", ref, "--restarts", "100",
         "-b", cells, "--min_ref", "10", "--min_alt", "10", "--threads", "1", "--seed", "4"],
        dest / "souporcell.log", stdout=likelihood)
    run([bin_dir / "troublet", "--alts", alt, "--refs", ref, "--clusters", likelihood],
        dest / "troublet.log", stdout=dest / "clusters.tsv")


def equivalent_inputs(inputs, dest):
    dest.mkdir()
    for name in ("ref.mtx", "alt.mtx"):
        lines = (inputs / name).read_text().splitlines()
        # VarTrix 1.1.22 writes a real coordinate header with unsigned integer tokens.
        text = "\n".join([lines[0].replace("integer", "real"), "% extra Matrix Market comment", "%", *lines[2:]]) + "\n"
        (dest / (name + ".gz")).write_bytes(gzip.compress(text.encode(), mtime=0))
    (dest / "barcodes.tsv.gz").write_bytes(gzip.compress((inputs / "barcodes.tsv").read_bytes(), mtime=0))


def optional_caller(vireo, source, manifest, root):
    r = json.loads(manifest.read_text())
    dest = root / "reference-vireo"
    with tarfile.open(source) as t:
        for key, member in r["public_example_files"].items():
            if "/cellSNP_mat/" not in key and not key.endswith("/donors.cellSNP.vcf.gz"):
                continue
            data = t.extractfile(member["member"]).read()
            if hashlib.sha256(data).hexdigest() != member["sha256"]:
                raise ValueError("Unexpected independently used Vireo reference")
            out = dest / key
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_bytes(data)
    calls = root / "direct-vireo"
    run([vireo, "--randSeed", "19", "--noPlot", "-o", calls, "-c", dest / "data/cellSNP_mat",
         "-d", dest / "data/donors.cellSNP.vcf.gz"], root / "direct-vireo.log")
    return calls / "donor_ids.tsv"


def independent(calls_path, vireo_path):
    with calls_path.open() as reader:
        calls = list(csv.DictReader(reader, delimiter="\t"))
    with vireo_path.open() as reader:
        vireo = {row["cell"]: row["donor_id"] for row in csv.DictReader(reader, delimiter="\t")}
    if set(vireo) != {row["barcode"] for row in calls}:
        raise ValueError("Vireo and Souporcell barcode axes differ")
    donors = sorted(set(vireo.values()) - {"unassigned", "doublet"})
    if len(donors) != 4:
        raise ValueError("Expected four reference donors")
    status = collections.Counter()
    pairs = collections.Counter()
    for row in calls:
        other = vireo[row["barcode"]]
        category = "singlet" if other in donors else other
        status[row["status"], category] += 1
        if row["status"] == category == "singlet":
            pairs[int(row["assignment"]), other] += 1
    best = max(sum(pairs[i, donor] for i, donor in enumerate(perm)) for perm in itertools.permutations(donors))
    return {"method": "Vireo 0.5.8 supplied-donor-genotype assignments; independently inferred labels, not ground truth",
            "common_barcodes": len(vireo), "both_singlets": status["singlet", "singlet"],
            "matching_donor_on_both_singlets_after_optimal_label_permutation": best,
            "cross_tabulation_rows_souporcell_columns_vireo": {
                a: {b: status[a, b] for b in ["singlet", "doublet", "unassigned"]}
                for a in ["singlet", "doublet", "unassigned"]}}


def assess(jar, bin_dir, inputs, root, direct, repeat):
    variants = root / "compressed"
    equivalent_inputs(inputs, variants)
    ref, alt, barcodes = [variants / n for n in ["ref.mtx.gz", "alt.mtx.gz", "barcodes.tsv.gz"]]

    def packaged(tag, program_dir, ref_file, code=0):
        dest = root / tag
        run(["java", "-jar", jar, "souporcell", "assign", "--ref", ref_file, "--alt", alt,
             "--barcodes", barcodes, "--donors", "4", "--out", dest, "--bin-dir", program_dir],
            root / (tag + ".log"), code)
        return dest

    result_dir = packaged("packaged", bin_dir, ref)
    tables = {}
    for name in ["clusters_tmp.tsv", "clusters.tsv"]:
        original_data = (direct / name).read_bytes()
        if (repeat / name).read_bytes() != original_data or (result_dir / "results" / name).read_bytes() != original_data:
            raise ValueError(f"Upstream repeat or packaged output differs for {name}; retain outputs and investigate")
        rows = list(csv.reader(original_data.decode().splitlines(), delimiter="\t"))
        has_header = name == "clusters.tsv"
        records = rows[1:] if has_header else rows
        if [r[0] for r in records] != (inputs / "barcodes.tsv").read_text().splitlines():
            raise ValueError(f"Barcode order differs for {name}")
        tables[name] = {"data_rows": len(records), "columns": len(rows[0]), "header_present": has_header,
                        "mismatched_data_rows": 0,
                        "normal_cli_byte_identical": True, "independent_repeat_byte_identical": True}
    with (direct / "clusters.tsv").open() as f:
        status = collections.Counter(r["status"] for r in csv.DictReader(f, delimiter="\t"))
    negative = {}
    # Valid individually but mispaired: swap two values' coordinate positions in REF alone.
    bad = root / "mispaired.mtx"
    lines = (inputs / "ref.mtx").read_text().splitlines()
    lines[3], lines[4] = lines[4], lines[3]
    bad.write_text("\n".join(lines) + "\n")
    for tag, binaries, matrix, code, sentinel in [
            ("mispaired", bin_dir, bad, 2, "FAIL2"), ("missing-runtime", root / "absent", ref, 3, "SKIP3")]:
        path = packaged(tag, binaries, matrix, code)
        warning = (path / "WARNINGS.md").read_text()
        if (path / "results").exists() or sentinel not in warning:
            raise ValueError(f"{tag} did not withhold results with an actionable warning")
        negative[tag] = {"exit": code, "warnings_file": True, "results_withheld": True,
                         "action": "Restore matching REF/ALT coordinate order." if code == 2 else
                                   "Install the pinned core and set --bin-dir."}
    text = (direct / "souporcell.log").read_text()
    used = int(re.search(r"total loci used (\d+)", text).group(1))
    return {"jar_sha256": hash_file(jar), "control_settings": {"donors": 4, "restarts": 100, "seed": 4,
            "threads": 1, "min_ref": 10, "min_alt": 10}, "retained_loci_for_clustering": used,
            "status_counts": dict(status), "tables": tables, "negative_controls": negative,
            "call_comparison": {"mapping": "identity; same labels in both original and packaged stages",
                                "matched_barcodes_and_assignments": sum(status.values()), "discrepancies": 0},
            "packaged_inputs": "gzip; VarTrix real-coordinate header, integer count tokens and extra Matrix Market comments"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ["archive", "reference_receipt", "bin_dir", "jar", "new_work"]:
        p.add_argument(arg, type=Path)
    p.add_argument("--vireo", type=Path)
    a = p.parse_args()
    root = a.new_work
    root.mkdir()
    inputs = root / "inputs"
    manifest = prepare(a.archive, a.reference_receipt, inputs)
    original(a.bin_dir, inputs, root / "direct")
    original(a.bin_dir, inputs, root / "direct-repeat")
    result = assess(a.jar, a.bin_dir, inputs, root, root / "direct", root / "direct-repeat")
    result["input"] = manifest
    result["upstream"] = json.loads((a.bin_dir.parent / "RUNTIME.json").read_text())
    if a.vireo:
        donor_calls = optional_caller(a.vireo, a.archive, a.reference_receipt, root)
        result["independent_classification_comparison"] = independent(root / "direct/clusters.tsv", donor_calls)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
