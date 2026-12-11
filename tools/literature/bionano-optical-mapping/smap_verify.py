"""Recompute SMAP review columns, compare all retained fields and check the deposited HG008 Access selection."""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_FLOOR
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

CONTROL = "Present_in_%_of_BNG_control_samples"
ADDED = ["review_event_class", "score_threshold", "score_status", "control_percent", "control_status",
         "mask_status", "review_status", "manual_decision", "manual_note"]


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_source(file):
    with file.open(encoding="utf-8", newline="") as stream:
        for raw in stream:
            if raw.startswith(("#h ", "#h\t")):
                columns = raw[2:].strip().split("\t")
                break
        else:
            raise ValueError("Missing header")
        rows = []
        for raw in stream:
            if raw.startswith(("#", '"#')) or not raw.strip():
                continue
            rows.append(dict(zip(columns, raw.rstrip("\r\n").split("\t"), strict=True)))
    return columns, rows


def event(typ):
    if typ in {"insertion", "deletion", "insertion_nbase", "deletion_nbase", "insertion_tiny", "deletion_tiny"}:
        return "indel"
    if typ == "inversion_partial":
        return "linked_inversion_detail"
    if typ in {"inversion", "inversion_paired", "inversion_nbase", "inversion_repeat"}:
        return "inversion"
    if typ in {"duplication", "duplication_split", "duplication_inverted"}:
        return "duplication"
    if typ in {"translocation_intrachr", "trans_intrachr_common", "trans_intrachr_segdupe", "trans_intrachr_nbase"}:
        return "intrachromosomal_class_unresolved"
    return "unmapped_type"


def mask_state(row, regions, key):
    if regions is None:
        return "NOT_SUPPLIED"
    endpoint = []
    for seq, pos in [("RefcontigID1", "RefStartPos"), ("RefcontigID2", "RefEndPos")]:
        chrom = key.get(row[seq])
        coord = int(Decimal(row[pos]).to_integral_value(rounding=ROUND_FLOOR)) - 1
        if chrom is not None and coord >= 0:
            if any(start <= coord < end for start, end in regions.get(chrom, ())):
                return "OVERLAP"
            endpoint.append((chrom, coord))
    if len(endpoint) != 2:
        return "INCOMPLETE_BREAKPOINTS"
    # For this comparison only, same-contig non-translocation spans were explicitly requested.
    (a, x), (b, y) = endpoint
    if a == b and not row["Type"].startswith(("trans", "fusion")):
        left, right = sorted((x, y))
        if any(start <= right and end > left for start, end in regions.get(a, ())):
            return "OVERLAP"
    return "CLEAR"


def expected(row, profile, regions, key):
    cls = event(row["Type"])
    score, cutoff = "NOT_APPLIED", "NA"
    c = Decimal(row["Confidence"])
    freq = row.get(CONTROL, "").strip()
    frequency = Decimal(freq) if freq not in {"", "-", "-1", "NA", "."} else None
    if frequency == -1:
        frequency = None
    presence = "AVAILABLE" if frequency is not None else "MISSING"
    mask = mask_state(row, regions, key)
    state = "INVENTORY"
    if profile == "absent-controls":
        state = ("LINKED_DETAIL" if frequency is None and cls == "linked_inversion_detail" else "UNRESOLVED" if frequency is None else
                 "ABSENT_IN_CONTROLS" if frequency == 0 else "OBSERVED_IN_CONTROLS")
    if profile == "p225":
        if cls == "linked_inversion_detail":
            score = "AUXILIARY"
        elif cls == "duplication":
            score = "UNSCORED_DUPLICATION" if c == -1 else "UNEXPECTED_DUPLICATION_SCORE"
        elif cls in {"indel", "inversion"}:
            cutoff = {"indel": "0.0", "inversion": "0.7"}[cls]
            score = ("MISSING" if c == -1 else "BELOW" if c < Decimal(cutoff)
                     else "BOUNDARY_REVIEW" if c == Decimal(cutoff) else "ABOVE")
        else:
            score = "UNSPECIFIED"
        presence = "MISSING" if frequency is None else "BELOW_1_PERCENT" if frequency < 1 else "AT_LEAST_1_PERCENT"
        if score == "AUXILIARY":
            state = "LINKED_DETAIL"
        elif presence == "AT_LEAST_1_PERCENT" or mask == "OVERLAP" or score == "BELOW":
            state = "EXCLUDE"
        elif presence == "BELOW_1_PERCENT" and mask == "CLEAR" and score in {"ABOVE", "UNSCORED_DUPLICATION"}:
            state = "QUEUE_FOR_MANUAL_REVIEW"
        else:
            state = "UNRESOLVED"
    return dict(zip(ADDED, [cls, cutoff, score, "NA" if frequency is None else str(float(frequency)),
                           presence, mask, state, "UNRECORDED", ""], strict=True))


def read_tsv(file):
    with file.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check(args, name, file, profile, rc, extra=None, mask=None, key=None):
    out = args.work / name
    cmd = [str(args.java), "-jar", str(args.jar), "bionano", "smap-review", "--profile", profile,
           "--input", str(file), "--out", str(out), "--no-config", "--no-log"] + (extra or [])
    run = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
    assert run.returncode == rc, (name, run.returncode, run.stdout, run.stderr)
    if rc == 3:
        assert "SKIP3" in (out / "WARNINGS.md").read_text()
    before_cols, before = read_source(file)
    after = read_tsv(out / "results/calls.tsv")
    assert len(before) == len(after)
    states, mask_counts, grouped = Counter(), Counter(), Counter()
    for old, new in zip(before, after, strict=True):
        assert list(new) == before_cols + ADDED
        assert {k: new[k] for k in before_cols} == old
        audited = expected(old, profile, mask, key)
        assert {k: new[k] for k in ADDED} == audited, (name, old["SmapEntryID"], new, audited)
        state = audited["review_status"]
        states[state] += 1
        mask_counts[audited["mask_status"]] += 1
        grouped[old["Type"], state] += 1
    stats = read_tsv(out / "results/summary.tsv")
    assert {(r["type"], r["review_status"]): int(r["call_rows"]) for r in stats} == dict(grouped)
    return dict(case=name, profile=profile, exit=rc, input_file=file.name, input_sha256=digest(file),
                rows=len(before), source_columns=len(before_cols), original_cells_checked=len(before_cols) * len(before),
                derived_cells_checked=len(ADDED) * len(before), groups_checked=len(grouped), dispositions=dict(states),
                mask_status=dict(mask_counts), outputs={f.name:digest(f) for f in sorted((out / "results").iterdir())})


def run(args):
    args.work.mkdir(parents=True, exist_ok=False)
    package_receipt = json.loads(args.reference_receipt.read_text())
    for f in package_receipt["source_files"]:
        assert digest(args.refs / f["file"]) == f["sha256"]
    h = args.refs / "HG008"
    high, unique = next(h.glob("*AllSVs.smap")), next(h.glob("*UniqueSVs.smap"))
    published_md5 = {}
    for line in (h / "checksums.md5").read_text().splitlines():
        tokens = line.split()
        if len(tokens) == 2:
            published_md5[Path(tokens[1].lstrip("*")).name] = tokens[0]
    for f in (high, unique):
        assert hashlib.md5(f.read_bytes()).hexdigest() == published_md5[f.name]
    audits = []
    for i, f in enumerate(sorted(p for p in args.refs.rglob("*.smap") if p.parent != h)):
        audits.append(check(args, "hg19-vap-" + str(i + 1), f, "inventory", 0, ["--reference-build", "GRCh37"]))
    vendor_gaps = defaultdict(list)
    for line in args.hg19_mask.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        chrom, start, end = line.split("\t")[:3]
        vendor_gaps[chrom].append((int(start), int(end)))
    identity = {k: k for k in vendor_gaps}
    legacy_vap = args.refs / "SoloFile/NA12878_DLE1_VAP_solo5.smap"
    audits.append(check(args, "hg19-vap-original-mask", legacy_vap, "inventory", 0,
                        ["--reference-build", "GRCh37", "--mask-bed", str(args.hg19_mask), "--mask-mode", "span",
                         "--position-origin", "one"], vendor_gaps, identity))
    audits.append(check(args, "hg002-inventory", next(args.hg002.glob("*.smap")), "inventory", 0, ["--reference-build", "GRCh38"]))
    audits.append(check(args, "omkar-missing-control-mask", next(args.omkar.glob("*.smap")), "p225", 3, ["--reference-build", "GRCh38"]))
    selected = check(args, "hg008-access-selection", high, "absent-controls", 0, ["--reference-build", "GRCh38"])
    original_selected = unique.read_bytes()
    assert (args.work / "hg008-access-selection/results/selected.smap").read_bytes() == original_selected
    source_header, selected_rows = read_source(unique)
    assert len(selected_rows) == 105 and len(read_source(high)[1]) == 1778
    audits.append(selected)
    gapfile = args.work / "ucsc-hg38-gaps.bed"
    gaps = defaultdict(list)
    with gzip.open(args.refs / "hg38-gap.txt.gz", "rt") as source, gapfile.open("w", newline="\n") as dst:
        for line in source:
            _, chrom, left, right, *_ = line.rstrip().split("\t")
            gaps[chrom].append((int(left), int(right)))
            dst.write(f"{chrom}\t{left}\t{right}\n")
    keys = {}
    original_key = next(args.hg002.glob("*key.txt"))
    keyfile = args.work / "hg38-map-key.tsv"
    with original_key.open() as source, keyfile.open("w", newline="\n") as dst:
        dst.write("ref_id\tbed_contig\n")
        for line in source:
            if not line[:1].isdigit():
                continue
            ident, name, _ = line.rstrip().split("\t")
            chrom = name.split()[0]
            keys[ident] = chrom
            dst.write(f"{ident}\t{chrom}\n")
    audits.append(check(args, "hg008-p225-substitute-mask", high, "p225", 0, ["--reference-build", "GRCh38",
                    "--mask-bed", str(gapfile), "--mask-mode", "span", "--position-origin", "one", "--contig-key", str(keyfile)], gaps, keys))
    return dict(status="PASS", jar_sha256=digest(args.jar), cases=audits,
                total_row_comparisons=sum(a["rows"] for a in audits),
                checked_original_cells=sum(a["original_cells_checked"] for a in audits),
                checked_derived_cells=sum(a["derived_cells_checked"] for a in audits),
                hg008_access_selection=dict(input_rows=1778, selected_rows=len(selected_rows), source_columns=len(source_header),
                   selected_bytes=len(original_selected), original_sha256=digest(unique),
                   packaged_sha256=selected["outputs"]["selected.smap"], exact_file_bytes_match=True,
                   criterion="Zero individuals in original all-controls percentage column, from the deposited already high-confidence AllSVs.smap"),
                substituted_mask=dict(origin="UCSC hg38 gap table", annotation_count=sum(map(len,gaps.values())),
                   chromosome_key_sha256=digest(original_key), local_mask_origin="one", overlap_rule="span",
                   p225_original_mask_used=False),
                independent_hg19_vendor_mask=dict(source="Zenodo 10422172 S21-7D, GRCh37", sha256=digest(args.hg19_mask),
                    input_intervals=sum(map(len, vendor_gaps.values())), historical_p225_mask=False),
                source_paper_raw_replays=0, original_proprietary_solve_or_access_executions=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("jar", "refs", "omkar", "hg002", "hg19-mask", "work", "receipt"):
        parser.add_argument("--" + arg, type=Path, required=True)
    parser.add_argument("--reference-receipt", type=Path, default=Path("docs/literature/bionano-optical-mapping/SMAP-REFERENCES.json"))
    parser.add_argument("--java", default="java")
    opts = parser.parse_args()
    if opts.receipt.exists():
        parser.error("Use a new receipt path")
    opts.receipt.write_text(json.dumps(run(opts), indent=2) + "\n", encoding="utf-8")
