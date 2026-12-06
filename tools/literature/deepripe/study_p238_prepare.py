"""Read the published SpliTWAS table and recover reference windows for its observed alleles."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
import zipfile

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
COHORTS = [(2, "CMC"), (3, "BGVEX")]
FIELDS = ["cohort", "study_variant", "chrom", "position", "paper_first", "paper_second",
          "transcript_strand", "genomic_reference_matches", "model", "RBP", "Ref_score", "Alt_Score"]
STUDY_VARIANT = re.compile(r"(chr[0-9XY]+)_(\d+)_(\d+)_.+_([ACGT])/([ACGT])_([+-])")


def reader(path):
    with zipfile.ZipFile(path) as book:
        strings = ["".join(node.itertext()) for node in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        def values(sheet):
            rows = ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml")).findall(".//m:row", NS)
            for row in rows:
                data = []
                for cell in row.findall("m:c", NS):
                    number = cell.findtext("m:v", "", NS)
                    data.append(strings[int(number)] if cell.get("t") == "s" else number)
                yield data
        return {sheet: list(values(sheet)) for sheet in (2, 3, 4, 5)}


def placed(label):
    match = STUDY_VARIANT.fullmatch(label)
    if match is None:
        raise ValueError(f"Unrecognized published allele label {label}")
    chrom, first, last, allele1, allele2, strand = match.groups()
    if first != last or allele1 == allele2:
        raise ValueError(f"Expected distinct SNP alleles at one position for {label}")
    return chrom, int(first), allele1, allele2, strand


def windows(labels):
    intervals = defaultdict(list)
    for label in labels:
        chrom, pos, _, _, _ = placed(label)
        intervals[chrom].append(pos)
    result = []
    for chrom, positions in sorted(intervals.items()):
        current = []
        for pos in sorted(set(positions)):
            if current and pos - current[0] > 16000:
                result.append((chrom, current))
                current = []
            current.append(pos)
        result.append((chrom, current))
    return result


def fetch_reference(root, entry):
    chrom, positions = entry
    start, end = positions[0] - 100, positions[-1] + 100
    name = f"hg19-{chrom}-{start}-{end}.json"
    url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg19&chrom={chrom}&start={start}&end={end}"
    path = root / name
    if not path.exists():
        with urlopen(Request(url, headers={"User-Agent": "OmicsMatic-study-validation"}), timeout=65) as reply:
            data = reply.read()
        parsed = json.loads(data)
        assert parsed["genome"] == "hg19" and parsed["chrom"] == chrom and len(parsed["dna"]) == end - start
        path.write_bytes(data)
    raw = path.read_bytes()
    src = json.loads(raw)
    assert src["genome"] == "hg19" and src["chrom"] == chrom and src["start"] == start and src["end"] == end
    seq = src["dna"].upper()
    assert len(seq) == end - start
    return ({(chrom, p): (seq[p - start - 100:p - start + 100], name) for p in positions},
            dict(name=name, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(), source_url=url))


def prepare(book, refs, output):
    assert hashlib.file_digest(book.open("rb"), "sha256").hexdigest() == BOOK_SHA
    tables = reader(book)
    labels = list(dict.fromkeys(x[2] for s, _ in COHORTS for x in tables[s][1:]))
    refs.mkdir(parents=True, exist_ok=True)
    output.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(5) as pool:
        slices = list(pool.map(lambda x: fetch_reference(refs, x), windows(labels)))
    sequences = {k: v for d, _ in slices for k, v in d.items()}
    (output / "window-sources.json").write_text(json.dumps([s for _, s in slices], indent=2) + "\n")
    samples, channels, summary = [], {}, {}
    with (output / "P238-complete-reference.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for sheet, cohort in COHORTS:
            assert tables[sheet][0] == ["RBP", "Model", "Variant", "Ref_score", "Alt_Score"]
            seen, model_channels = {}, {}
            counts = Counter()
            for rbp, model, label, ref_score, alt_score in tables[sheet][1:]:
                if label not in seen:
                    chrom, pos, a, b, strand = placed(label)
                    seq, source = sequences[(chrom, pos)]
                    base = seq[99]
                    which = "first" if base == a else "second" if base == b else "neither"
                    comp = str.maketrans("ACGT", "TGCA")
                    effective = b if strand == "+" else b.translate(comp)
                    status = ("unchanged" if base == effective else "observed_alternate"
                              if base in (a, b) and effective in (a, b) else "outside_stated_genomic_pair")
                    counts[strand, which, status] += 1
                    seen[label] = [cohort, label, chrom, pos, a, b, strand, which]
                    samples.append(dict(id=cohort+"|"+label, cohort=cohort, study_variant=label,
                                        chrom=chrom, position=pos, allele1=a, allele2=b, strand=strand,
                                        reference=base, file=source, sequence=seq, historical_effective=status))
                    model_channels[label] = defaultdict(list)
                model_channels[label][model].append(rbp)
                writer.writerow([*seen[label], model, rbp, ref_score, alt_score])
            for groups in model_channels.values():
                if not channels:
                    channels = dict(groups)
                assert groups == channels
            summary[cohort] = {"study_units": len(seen), "score_rows": len(tables[sheet]) - 1,
                               "genomic_alleles": len({tuple(v[2:6]) for v in seen.values()}),
                               "strand_reference_effective_counts": {"|".join(k): v for k,v in sorted(counts.items())}}
    (output / "P238-complete-panel.json").write_text(json.dumps(dict(variants=samples, channels=channels)))
    (output / "P238-reference-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary),flush=True)


BOOK_SHA = "40cb5700ab846fc9ad89c8955402d7c56b27912c51dc0ecc02608b6e0e03427b"
if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workbook", type=Path, required=True)
    ap.add_argument("--original-windows-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    prepare(args.workbook, args.original_windows_dir, args.out)
