"""Run IBDseq directly and through OmicsMatic on five public study controls; publish aggregate metrics."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

from study_inputs import OLD, sha

SMALL = ("hazelton-gt", "hazelton-gp99", "negative-diploid")
LARGE = ("eur-merged", "eur-transversions")
SOURCE_SHA = "6b750f46f5557e8c5e2f612449d34510c14392d427632ee850de5e96e5d0c2e1"

def direct_or_package(root, jar, upstream):
    """Use a fresh direct/ or packaged/ directory. Run study_inputs.py merge first."""
    assert jar.is_file()
    if upstream:
        assert sha(jar) == SOURCE_SHA
    outputs = root / ("direct" if upstream else "packaged")
    outputs.mkdir(mode=0o700)
    if not upstream:
        preps = root / "packaged-prep"
        preps.mkdir(mode=0o700)
        for tag in ("all", "transversions"):
            command = ["java", "-Xmx3g", "-jar", str(jar), "ibdseq", "prepare-panel",
                       "--study", str(OLD / "source-hazelton.ch3.vcf"), "--reference", str(root / "eur-matched.vcf.gz"),
                       "--out", str(preps / tag), "--transversions", str(tag == "transversions").lower()]
            with (preps / (tag + ".stdout")).open("xb") as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    for name in SMALL + LARGE:
        threads = 2 if name in SMALL else 4
        vcf = root / (name + ".vcf")
        if upstream:
            command = ["java", "-Xmx4g", "-jar", str(jar), "gt=" + str(vcf),
                       "out=" + str(outputs / name), "nthreads=" + str(threads)]
        else:
            if name in LARGE:
                vcf = root / "packaged-prep" / ("all" if name == LARGE[0] else "transversions") / "panel.vcf"
            command = ["java", "-Xmx4g", "-jar", str(jar), "ibdseq", "detect", "--vcf", str(vcf),
                       "--out", str(outputs / name), "--threads", str(threads)]
        with (outputs / (name + ".stdout")).open("xb") as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)

def canonical_vcf(path):
    """Accept extra ## metadata while hashing every sample name, marker field and genotype in order."""
    h = hashlib.sha256()
    with path.open("rb") as src:
        for line in src:
            if not line.startswith(b"##"):
                h.update(line)
    return h.hexdigest()

def file_rows(path):
    with path.open("rb") as src:
        return Counter(line.rstrip(b"\r\n") for line in src)

def pairs(path):
    with path.open() as source:
        return list(csv.DictReader(source, delimiter="\t"))

def sample_set(path):
    with path.open() as source:
        return {line.split()[1] for line in source}

def genetic_map():
    positions = {}
    for name in ("negative-diploid", "hazelton-gt"):
        with (OLD / (name + ".bim")).open() as source:
            for row in source:
                chrom, _, cm, bp, _, _ = row.split()
                positions[chrom, int(bp)] = float(cm)
    return positions

def scores(queries, references, minimum):
    eligible = [q for q in queries if q[2] - q[1] >= minimum]
    targets = defaultdict(list)
    for key, start, end in references:
        targets[key].append((start, end))
    matched = 0
    for key, start, end in eligible:
        overlap = max((max(0.0, min(b, end) - max(a, start)) for a, b in targets[key]), default=0)
        if overlap >= 0.5 * (end - start):
            matched += 1
    return dict(eligible=len(eligible), matched=matched)

def classify_ibd(path, ancient, cm):
    counts = Counter()
    ancient_intervals = []
    for line in path.read_text().splitlines():
        a, _, b, _, chrom, bp1, bp2, _ = line.split()
        count = int(a in ancient) + int(b in ancient)
        counts[("reference_reference", "ancient_reference", "ancient_ancient")[count]] += 1
        if count == 2:
            start = cm[chrom, int(bp1)]
            end = cm[chrom, int(bp2)]
            assert end >= start
            ancient_intervals.append((tuple(sorted([a, b])), start, end))
    return {k:counts[k] for k in ("ancient_ancient", "ancient_reference", "reference_reference")}, ancient_intervals

def compare(root, jar):
    meta = json.loads((root / "merged-source.json").read_text())
    prep = {}
    for name, tag in zip(LARGE, ("all", "transversions")):
        folder = root / "packaged-prep" / tag
        a = canonical_vcf(root / (name + ".vcf"))
        b = canonical_vcf(folder / "panel.vcf")
        assert a == b
        metrics = {r["metric"]:int(r["value"]) for r in pairs(folder / "panel-summary.tsv")}
        assert metrics["matched_variants"] == meta["matched_variants" if tag == "all" else "matched_transversions"]
        prep[tag] = dict(identical_vcf_header_and_data_rows=True, data_sha256=a, metrics=metrics)
    truth = [(tuple(sorted((r["iid1"], r["iid2"]))),float(r["start_cm"]),float(r["end_cm"]))
             for r in pairs(OLD / "ancibd-measured.cm.tsv")]
    assert len(truth) == 7
    marker_map = genetic_map()
    panels = {}
    for name in SMALL + LARGE:
        small_negative = name == "negative-diploid"
        comp = [] if small_negative else truth
        if small_negative:
            assert len(pairs(OLD / "negative-diploid.ancibd.tsv")) == 0
        ids = sample_set(OLD / (("negative-diploid" if small_negative else "hazelton-gt") + ".fam"))
        direct = root / "direct" / name
        packaged = root / "packaged" / name
        stats = {}
        for ext in ("ibd", "hbd", "r2.filtered"):
            source = Path(str(direct) + "." + ext)
            target = packaged / ("segments." + ext)
            original_rows = file_rows(source)
            target_rows = file_rows(target)
            assert original_rows == target_rows, (name, ext)
            stats[ext] = dict(rows=sum(original_rows.values()), identical_row_multiset=True,
                              identical_bytes=sha(source) == sha(target))
        log = Path(str(direct) + ".log").read_text()
        normalized = {k: int(re.search(pattern, log).group(1)) for k, pattern in {
            "samples":r"\bsamples\s*:\s*(\d+)", "markers":r"\bmarkers\s*:\s*(\d+)",
            "markers_passing_allele_count":r">= minalleles\s*:\s*(\d+)",
            "ld_thinned_markers":r"LD-thinned\s*:\s*(\d+)"}.items()}
        groups, segments = classify_ibd(packaged / "segments.ibd", ids, marker_map)
        overlap = {}
        for minimum in (5, 8):
            overlap[str(minimum) + "_cM"] = dict(ibdseq_queries=scores(segments, comp, minimum),
                                                 ancibd_queries=scores(comp, segments, minimum))
        with (packaged / "segments.hbd").open() as hbd:
            ancient_hbd = sum(line.split()[0] in ids for line in hbd)
        status = json.loads((packaged / "analysis-status.json").read_text())
        assert status["exit_code"] == 0
        panels[name] = dict(caller_statistics=normalized, outputs=stats, ibd_pair_classes=groups,
                            ancient_hbd=ancient_hbd, ancibd_comparator_segments=len(comp),
                            half_covered_by_single_other_segment=overlap, packaged_status=status)
    report = dict(status="PASS", packaged_jar_sha256=sha(jar), original_jar_sha256=SOURCE_SHA,
                  original_version="IBDseq r1206", chromosome="3", reference_build="GRCh37",
                  parameters=dict(minalleles=2,ibdlod=3,ibdtrim=0,errormax=0.001,errorprop=0.25,
                                  r2window=500,r2max=0.15,threads_small=2,threads_merged=4),
                  source_panels=json.loads((root / "source-panels.json").read_text()),
                  independent_merge=meta, native_panel_preparation=prep, panels=panels,
                  overlap_definition="Same unordered ancient pair and chromosome. A qualifying query in cM matches when one other segment covers at least half its length. Other segments have no minimum length. Empty counts are not a performance estimate.",
                  scope="Measured public P078 controls; this is not the four-individual Afanasievo downsampling experiment. Source r1206 defaults are identified here, not attributed to P078.")
    with (root / "publication/STUDY-COMPARISON.json").open("x") as out:
        json.dump(report, out, indent=2)
        out.write("\n")

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["original", "package", "compare"])
    p.add_argument("root", type=Path)
    p.add_argument("jar", type=Path)
    args = p.parse_args()
    if args.mode == "compare":
        compare(args.root, args.jar)
    else:
        direct_or_package(args.root, args.jar, args.mode == "original")
