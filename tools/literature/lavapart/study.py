# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently verify Fu et al. R051 LAVA partition outputs against published files."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
from pathlib import Path
import xml.etree.ElementTree as ET


_REV = "9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0"
_PREFIX = {"nonPAR": "1000G_EUR_full_female_chrX", "PAR1": "1000G.sex.combine.eur.PAR1",
           "PAR2": "1000G.sex.combine.eur.PAR2"}
_LOC = "locdef.locfile.eur.complete.par1.par2"
_XML = "PMC12256796.1.xml"
_HASH = {
    "1000G.sex.combine.eur.PAR1.bed": "aabadc75bf5347203565846365f86141d8f20b41c3d8459f69429f3cd1cbe2e0",
    "1000G.sex.combine.eur.PAR1.bim": "ca26e74b20111c5e38ed472f6c2260e08431ece819bcf3e88b1a8c3e6da4e74d",
    "1000G.sex.combine.eur.PAR1.fam": "87b37637b5322010ff47558a4257915a9d264161ccb95d42c1b12ae3b14aff8d",
    "1000G.sex.combine.eur.PAR2.bed": "0959473263d34636dd22b42504f7d95c12d7b808d0283132d3462a4fdfbfe878",
    "1000G.sex.combine.eur.PAR2.bim": "886c9deb8c7b43547cc10c91a44ca2b4f3aac037085b369308cd24b876a15d58",
    "1000G.sex.combine.eur.PAR2.fam": "87b37637b5322010ff47558a4257915a9d264161ccb95d42c1b12ae3b14aff8d",
    "1000G.sex.combine.eur.full.PAR1_blocks": "e71cdf75414a6bfdc64c0b2a90994f993f0c36247ca74f7a34d7ceb2b9f207a4",
    "1000G.sex.combine.eur.full.PAR1_ldblocks.breaks": "ee7d65b9e37cba844191574b2047dea98543b4fbae472ce8bf150226504ff7ee",
    "1000G_EUR_full_female_chr23_blocks": "150e2d049fafde65935d7cca933d72b9d81734dbbec102748d6854336454a101",
    "1000G_EUR_full_female_chrX.bed": "cd41d2433e4fbad44a32ecb27b194ac32b923862b2e1cb5e490d31cfc785c2e2",
    "1000G_EUR_full_female_chrX.bim": "8b1826572c068b61613b4729e288cf581217c18b7b4b0d83e4d33f88edfb36cf",
    "1000G_EUR_full_female_chrX.fam": "82d0ebc2f4e6f0c150a86652fab9ee078ccd0ce8e2efde956df1255db748f0dc",
    "1000G_EUR_full_female_chrX_ldblocks.breaks": "1937bd4486d7db1edf5a3244b2e897025803c54f72c5df54fb80a77ed097d617",
    "PMC12256796.1.xml": "5968498f6482b60002fcaa7fd65a4b2ccca894eb091afde15841ad88cd0529b0",
    "locdef.locfile.eur.complete.par1.par2": "372044cf01fcc651244984718cfed08ddd93aae0503f7e34712abb8739c1b2cc",
    "mmc1.pdf": "b8a2d006888ef1cf889f852b10dd1f0b68397d85998063f2058126cf2188d9f5",
    "readme": "9abd5450cf789d3b92be3e7a5a7cb1d8873b595df3463cb5cd056b5af641392e"
}
_BREAKS = "RANK METRIC METRIC_MIN INDEX_FILT INDEX_ALL POSITION POS_LOWER POS_UPPER"
_BLOCKS = "start stop size.filt size.all"
_PANEL = "samples variants retained min_size window maf split_prop margin maximum refine"


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _reference(refs, name):
    data = (refs / name).read_bytes()
    _check(sha256(data).hexdigest() == _HASH[name], f"Check the pinned source for {name}")
    return data


def _table(data, header):
    reader = csv.reader(StringIO(data.decode("utf-8")), delimiter="\t", strict=True)
    fields = header.split()
    _check(next(reader, None) == fields, f"Expected TSV columns {header}")
    rows = list(reader)
    _check(rows and all(len(row) == len(fields) and all(row) for row in rows),
           f"Check row lengths and missing fields under {header}")
    return rows


def _panel(refs, name):
    """Count PLINK genotypes with bit masks, omitting missing observations for MAF."""
    prefix = _PREFIX[name]
    samples = _reference(refs, prefix + ".fam").splitlines()
    sexes = Counter(s.split()[4].decode() for s in samples)
    _check(sexes == ({"2": 263} if name == "nonPAR" else {"0": 489}), f"Check {name} FAM")
    bp = [int(s.split()[3]) for s in BytesIO(_reference(refs, prefix + ".bim"))]
    _check(bp == sorted(bp) and bp[0] > 0, f"Unsorted or invalid {name} positions")
    bed = _reference(refs, prefix + ".bed")
    n = len(samples)
    width = (n + 3) // 4
    _check(bed[:3] == bytes([108, 27, 1]) and len(bed) == 3 + width * len(bp), f"Check {name} BED")
    mask = (4**n - 1) // 3
    kept, missing_rows = [], 0
    for i, start in enumerate(range(3, len(bed), width)):
        row = int.from_bytes(bed[start:start + width], "little")
        lo, hi = row & mask, (row >> 1) & mask
        hom = (lo & hi).bit_count()
        het = hi.bit_count() - hom
        observed = n - (lo.bit_count() - hom)
        missing_rows += observed < n
        copies = 2 * hom + het
        if (max(hom, het, observed - hom - het) < observed and
                min(copies, 2 * observed - copies) * 50 >= observed):
            kept.append(i)
    summary = dict(samples=n, fam_sex_codes=dict(sexes), variants=len(bp), retained=len(kept),
                   variants_with_missing_calls=missing_rows, first_bp=bp[0], last_bp=bp[-1])
    return bp, kept, summary


def _verify_partition(refs, run, name):
    bp, kept, summary = _panel(refs, name)
    if name == "PAR2":
        _check(b"No blocks found in PAR2" in _reference(refs, "readme"), "Check the PAR2 note")
        status = json.loads((run / "analysis-status.json").read_text(encoding="utf-8"))
        _check(len(kept) < 2500 and status.get("status") == "skipped" and status.get("exit_code") == 3
               and "SKIP3" in (run / "WARNINGS.md").read_text(encoding="utf-8")
               and not any((run / s).exists() for s in ("breaks.tsv", "blocks.tsv", "panel.tsv")),
               "The short PAR2 panel must be skipped without partition products")
        return dict(summary, generated_blocks=0, skipped=True), []

    panel, = _table((run / "panel.tsv").read_bytes(), _PANEL)
    _check(list(map(int, panel[:5])) == [summary["samples"], len(bp), len(kept), 2500, 200]
           and list(map(float, panel[5:9])) == [0.01, 0.1, 0.01, 0.25] and panel[9] == "true",
           f"Wrong {name} samples, variant counts or partition settings")
    prefix = "1000G.sex.combine.eur.full.PAR1" if name == "PAR1" else _PREFIX[name]
    breaks = _table(_reference(refs, prefix + "_ldblocks.breaks"), _BREAKS)
    blocks = _table(_reference(refs, prefix.replace("chrX", "chr23") + "_blocks"), _BLOCKS)
    _check(len(breaks) == len(blocks) + 1 and len(blocks) == (4 if name == "PAR1" else 71),
           f"Unexpected {name} block count")
    _check(sorted(int(r[0]) for r in breaks[1:-1]) == list(range(1, len(blocks))),
           f"Check {name} split ranks")
    observed = _table((run / "breaks.tsv").read_bytes(), _BREAKS)
    _check(len(observed) == len(breaks), f"Wrong {name} breakpoint count")
    for k, (row, ref) in enumerate(zip(observed, breaks, strict=True)):
        _check(row[0] == ref[0] and row[3:] == ref[3:], f"{name} breakpoint {k} differs")
        for j in (1, 2):
            _check(format(float(row[j]), ".6g") == ref[j],
                   f"{name} breakpoint {k} {_BREAKS.split()[j]} differs at printed precision")
        filt, raw, pos = map(int, row[3:6])
        if k == 0 or k == len(blocks):
            # Interior indexes are zero-based. The upper sentinel uses row counts.
            expected = (0, 0, bp[0]) if k == 0 else (len(kept), len(bp), bp[-1])
            _check((filt, raw, pos) == expected, f"{name} outer bound {k} differs")
        else:
            lower, upper = map(int, row[6:8])
            _check(raw == kept[filt] and bp[raw] == lower <= pos <= upper == bp[kept[filt + 1]],
                   f"{name} retained marker flanks disagree at breakpoint {k}")

    _check(_table((run / "blocks.tsv").read_bytes(), _BLOCKS) == blocks,
           f"{name} intervals or reported block sizes differ from the study")
    intervals = []
    # The printed sizes are index differences, not counts inside physical bounds.
    marker_bp = [bp[i] for i in kept]
    membership = []
    for i, row in enumerate(blocks):
        left, right = breaks[i:i + 2]
        start, stop = int(left[5]), int(right[5]) - 1
        nf, na = (int(right[j]) - int(left[j]) for j in (3, 4))
        _check([start, stop, nf, na] == list(map(int, row)), f"{name} block {i + 1} inconsistent")
        intervals.append((start, stop))
        all_count, retained_count = (bisect_right(x, stop) - bisect_left(x, start)
                                     for x in (bp, marker_bp))
        membership.append(dict(start=start, stop=stop, size_all=na, size_filt=nf,
                               inside_all=all_count, inside_filt=retained_count))
    summary.update(generated_blocks=len(blocks), reproduced_breaks=len(breaks),
                   metrics_checked=2 * len(breaks), panel=dict(zip(_PANEL.split(), panel, strict=True)),
                   membership=membership,
                   size_disagreements=sum(r["inside_all"] != r["size_all"] or
                                          r["inside_filt"] != r["size_filt"] for r in membership))
    return summary, intervals


def _manuscript(refs):
    import pypdf

    article = ET.fromstring(_reference(refs, _XML))
    paragraphs = ["".join(p.itertext()) for p in article.findall(".//body//p")]
    _check(all(term in paragraphs[29] for term in ("2ϕ in males", "ϕ in females", "3ϕ/2",
                                                  "ϕ/2 in males", "ϕ/4 in females", "3ϕ/8")),
           "Check the two expected XI models in the article")
    _check(all(term in paragraphs[30] for term in ("263 female", "71 LD blocks", "five LD blocks",
                                                  "excluding the MHC", "2,479 LD blocks", "2,500", "ϕ≈0.031")),
           "Check the article's block counts and MHC exclusion")
    pdf = pypdf.PdfReader(BytesIO(_reference(refs, "mmc1.pdf")))
    page = pdf.pages[44].extract_text()
    _check("Table S8." in page, "Check supplement page 45")
    table = {}
    for line in page.splitlines():
        parts = line.split()
        if len(parts) < 4 or not parts[-3].isdigit():
            continue
        label = " ".join(parts[:-3])
        _check(label not in table, f"Duplicate Table S8 row for {label}")
        table[label] = dict(length=int(parts[-3]), blocks=int(parts[-2]), mean_bp=float(parts[-1]))
    _check(list(table) == [str(i) for i in range(1, 23)] +
           ["Autosomes", "chrX, non-PAR", "chrX, PAR", "chrX"], "Incomplete Table S8")
    return table


def _ratios(x, autosomes):
    # Predicted XI under the paper's two active-allele scenarios. The observed
    # GENESIS heritability ratio cannot be recovered from block counts alone.
    phi = x / autosomes
    return dict(x_blocks=x, autosomal_blocks=autosomes, phi=phi,
                expected_XI={"X=AA": dict(male=2 * phi, female=phi, combined=1.5 * phi),
                             "X=A": dict(male=phi / 2, female=phi / 4, combined=3 * phi / 8)})


def _widths(intervals):
    return sum(stop - start + 1 for start, stop in intervals) / len(intervals)


def verify(refs: Path, nonpar: Path, par1: Path, par2: Path) -> dict:
    """Verify three Java output directories against the unmodified original basenames."""
    table = _manuscript(refs)
    regions = {}
    regions["nonPAR"], non = _verify_partition(refs, nonpar, "nonPAR")
    regions["PAR1"], first = _verify_partition(refs, par1, "PAR1")
    regions["PAR2"], _ = _verify_partition(refs, par2, "PAR2")
    locations = _table(_reference(refs, _LOC), "LOC CHR START STOP")
    by_chr = {i: [] for i in range(1, 24)}
    for i, row in enumerate(locations, start=1):
        loc, chrom, start, stop = map(int, row)
        _check(loc == i and 1 <= chrom <= 23 and 1 <= start <= stop, f"Invalid locus {i}")
        blocks = by_chr[chrom]
        _check(not blocks or blocks[-1][1] < start, f"Unordered or overlapping locus {loc}")
        blocks.append((start, stop))
    autosomes = []
    for chrom in range(1, 23):
        record = table[str(chrom)]
        blocks = by_chr[chrom]
        _check(len(blocks) == record["blocks"] and round(_widths(blocks), 1) == record["mean_bp"],
               f"Chromosome {chrom} disagrees with Table S8")
        autosomes.extend(blocks)

    supplied = (154931044, 155260560)
    par = first + [supplied]
    x = by_chr[23]
    _check(x == first + non + [supplied], "Regenerated intervals plus PAR2 differ from the complete locus file")
    _check(len(autosomes) == table["Autosomes"]["blocks"] == 2495 and
           len(non) == table["chrX, non-PAR"]["blocks"] == 71 and
           len(par) == table["chrX, PAR"]["blocks"] == 5 and len(x) == table["chrX"]["blocks"] == 76,
           "Check the aggregate counts in Table S8")
    p2 = regions["PAR2"]
    observed = (p2["first_bp"], p2["last_bp"])
    _check(supplied[0] <= observed[0] <= observed[1] <= supplied[1], "PAR2 outside its supplied interval")
    _check(round(_widths(autosomes)) == table["Autosomes"]["mean_bp"] and
           round(_widths(non)) == table["chrX, non-PAR"]["mean_bp"], "Check mean inclusive interval lengths")
    alternative = {"chrX, PAR": _widths(first + [observed]), "chrX": _widths(first + non + [observed])}
    _check(all(round(width) == table[key]["mean_bp"] for key, width in alternative.items()),
           "Check the PAR2 endpoint sensitivity")
    lengths = sum(table[str(i)]["length"] for i in range(1, 23))
    return dict(status="PASS", source_commit=_REV, sha256=_HASH, panels=regions,
                generated_blocks=len(first) + len(non), supplied_PAR2=dict(loc=len(locations),
                start=supplied[0], stop=supplied[1]), chromosome_X_intervals_verified=len(x),
                table_s8=table, lengths_1_to_22_sum=lengths,
                printed_autosomal_length_minus_sum=table["Autosomes"]["length"] - lengths,
                archived_mean_bp={"chrX, PAR": _widths(par), "chrX": _widths(x)},
                mean_bp_using_PAR2_marker_range=alternative,
                article_excluding_MHC=_ratios(len(x), 2479), complete_archive=_ratios(len(x), len(autosomes)),
                warnings=[
                    "The PAR FAM files code sex as unknown. The panel composition follows the authors' labels.",
                    "The authors' final locus file supplies one PAR2 interval. The partitioner generated none.",
                    "Block sizes are index differences. Inclusive physical membership can differ at both ends.",
                    "Table S8 includes 2,495 autosomal blocks. The article states 2,479 after MHC exclusion. "
                    "The identities of all 16 excluded blocks cannot be established from the full file.",
                    "The aggregate autosomal length in Table S8 differs from the sum of its 22 rows.",
                    "The printed PAR and X means differ from archived lengths. Using PAR2 marker endpoints "
                    "reproduces the printed means after rounding, but the authors' convention remains unverified.",
                    "Expected XI values use LD counts. Observed heritability ratios require separate estimates.",
                ])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("refs", "nonpar", "par1", "par2"):
        parser.add_argument("--" + option, type=Path, required=True)
    try:
        print(json.dumps(verify(**vars(parser.parse_args())), indent=2, allow_nan=False))
    except (OSError, ValueError, ImportError, csv.Error) as exc:
        parser.exit(2, f"FAIL2. {exc}\nCheck the pinned source files, pypdf and all three analysis directories.\n")
