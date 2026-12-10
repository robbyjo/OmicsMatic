"""Prepare P201 aggregate coordinate checks from the unmodified public study tables."""
import argparse
import collections
import csv
import gzip
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

CELLS = ("mono", "neut", "tcel")
S4_NAME = "TableS4_INDO_sQTL_perm_GRCh38_allchrs_full.tsv"
S5_NAME = "TableS5_INDO_sQTL_nominal_GRC38_allchrs.tsv"
MEMBERS = "Supplementary_Tables_and_Files/Supplementary_Tables/"

def digest(stream):
    ans = hashlib.sha256()
    for block in iter(lambda: stream.read(4 << 20), b""):
        ans.update(block)
    return ans.hexdigest()

def read_indonesian(path, leads, compare_all):
    coordinates = collections.defaultdict(set)
    counts = collections.Counter()
    with path.open() as handle:
        rows = csv.reader(handle, delimiter="\t")
        header = ["row_name"] + next(rows)  # R write.table retained its row names.
        offsets = {x: header.index(x) for x in ("var_id", "var_chr", "var_from", "var_to", "phe_id", "phe_chr", "phe_from", "phe_to", "dist_phe_var")}
        for row in rows:
            if len(row) != len(header):
                raise ValueError("Unexpected P201 row width")
            key, chrom, start, end, pid, pc, ps, pe, distance = (row[i] for i in offsets.values())
            counts["rows"] += 1
            counts["rows_without_rsid"] += not key.startswith("rs")
            if distance == "NA":
                counts["missing_phenotype_variant_distance"] += 1
            else:
                counts["in_250kb_of_reported_phenotype"] += abs(int(distance)) <= 250000
            valid_locus = start.isdigit() and end.isdigit() and chrom not in {"NA", "."}
            counts["missing_variant_locus"] += not valid_locus
            counts["single_base_variant_intervals"] += valid_locus and start == end
            pchr, raw_start, raw_end, _ = pid.split(":", 3)
            counts["phenotype_id_matches_table_as_zero_start"] += (pc.removeprefix("chr"), int(ps), int(pe)) == (pchr.removeprefix("chr"), int(raw_start) + 1, int(raw_end))
            if valid_locus and key.startswith("rs") and (compare_all or key in leads or chrom.removeprefix("chr") == "22"):
                coordinates[key].add(("chr"+chrom.removeprefix("chr"), int(start), int(end)))
    counts["rsids_retained_by_panel_definition"] = len(coordinates)
    counts["rsids_with_multiple_target_loci"] = sum(len(loci)>1 for loci in coordinates.values())
    return coordinates, dict(counts)

def table7(z):
    name = MEMBERS + "TableS7_LAIQTLres.xlsx"
    with zipfile.ZipFile(io.BytesIO(z.read(name))) as x:
        shared = ["".join(i.itertext()) for i in ET.fromstring(x.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(x.read("xl/worksheets/sheet1.xml"))
        out = {}
        genes = set()
        high = set()
        high_pairs = 0
        high_mentions = 0
        high_sites = set()
        for row in sheet.findall(".//{*}row"):
            cells = {}
            for c in row.findall("{*}c"):
                value = c.findtext("{*}v")
                if value is not None:
                    cells[re.sub(r"\d+$", "", c.get("r"))] = shared[int(value)] if c.get("t") == "s" else value
            if not re.fullmatch(r"chr[^_]+_\d+", cells.get("A","")):
                continue
            chrom, pos = cells["A"].split("_")
            coord = (chrom, int(pos), int(pos))
            if coord in out:
                raise ValueError("Duplicate Table S7 coordinate")
            targets = {g.strip() for g in cells.get("E","").split(",") if g.strip() and g.strip() != "NA"}
            genes.update(targets)
            out[coord] = cells["B"]
            if float(cells["B"]) > .7:
                high_sites.add(coord)
                high.update(targets)
                high_pairs += len(targets)
                high_mentions += len([g for g in cells.get("E", "").split(",") if g.strip() and g.strip() != "NA"])
    return out, {"unique_GRCh38_positions": len(out), "distinct_target_labels": len(genes),
                 "strict_R2_above_0_7": len(high_sites), "distinct_target_labels_above_0_7": len(high),
                 "unique_variant_gene_pairs_above_0_7":high_pairs, "gene_mentions_above_0_7":high_mentions,
                 "article_figure_2E_positions": 9, "article_figure_2E_genes": 11}

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path)
    ap.add_argument("out", type=Path)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    s4, s4_counts = read_indonesian(a.raw / "S4.tsv", set(), True)
    s5, s5_counts = read_indonesian(a.raw / "S5.tsv", set(), True)
    with zipfile.ZipFile(a.raw / "mmc2.zip") as z:
        s7, audit7 = table7(z)
        source_identity = {}
        for file, member in [("S4.tsv",S4_NAME),("S5.tsv",S5_NAME)]:
            with z.open(MEMBERS+member) as member_stream, (a.raw/file).open("rb") as figshare:
                h1, h2 = digest(member_stream), digest(figshare)
            source_identity[file] = {"supplement_sha256":h1, "figshare_sha256":h2, "identical":h1==h2}
    s7_pos = set(s7)
    for name, targets in [("S4",s4),("S5",s5)]:
        audit7[name+"_positions_matched"] = len(s7_pos & {p for positions in targets.values() for p in positions})
    with (a.out/"target.tsv").open("w") as target:
        target.write("table\trsid\tchrom\tstart\tend\tin_S7\n")
        for table, records in [("S4",s4),("S5",s5)]:
            for key, coords in sorted(records.items()):
                for ch, lo, hi in sorted(coords):
                    target.write(f"{table}\t{key}\t{ch}\t{lo}\t{hi}\t{int((ch,lo,hi) in s7_pos)}\n")
    leading = {x.encode() for x in s4} | {x.encode() for x in s5}
    cohort_audit = {}
    panel = {}
    for cell_index, cell in enumerate(CELLS):
        stats = collections.Counter()
        path = a.raw/(cell+"_psi_peer_10_all_summary.txt.gz")
        with gzip.open(path, "rb") as src:
            for line in src:
                locus, rsid, tail = line.split(None, 2)
                stats["all_association_rows"] += 1
                chr22 = locus.startswith(b"22:")
                if chr22 or rsid in leading:
                    stats["selected_association_rows"] += 1
                    if (locus,rsid) not in panel:
                        panel[(locus, rsid)] = [0,0,0]
                    panel[(locus,rsid)][cell_index] += 1
            cohort_audit[cell] = dict(stats)
    header = "id\tchrom\tstart\tend\tstrand\n"
    cross_header = "id\tchrom\tpos\trsid\tref_allele\talt_allele\tmono_rows\tneut_rows\ttcel_rows\n"
    span_count = 0
    point_count = 0
    coords = {}
    with (a.out/"crosswalk.tsv").open("w") as cross, (a.out/"points.tsv").open("w") as out, (a.out/"allele-spans.tsv").open("w") as spans:
        out.write(header)
        cross.write(cross_header)
        spans.write(header)
        span_keys = set()
        for (locus, rsid), memberships in sorted(panel.items()):
            coord, ref, alt = locus.decode().split("_")
            chrom, pos = coord.split(":")
            chrom = "chr"+chrom
            start = int(pos)
            key = (chrom, start)
            if key not in coords:
                point_count += 1
                coords[key] = f"P{point_count}"
                out.write(f"{coords[key]}\t{chrom}\t{start}\t{start}\t+\n")
            trailing = "\t".join([rsid.decode(),ref,alt] + list(map(str,memberships)))
            cross.write(f"{coords[key]}\t{chrom}\t{start}\t{trailing}\n")
            if (len(ref) != 1 or len(alt) != 1) and re.fullmatch(r"[ACGTN]+", ref) and re.fullmatch(r"[ACGTN]+", alt):
                stop = start + len(ref) - 1
                span_key = (chrom,start,stop)
                if span_key not in span_keys:
                    span_count += 1
                    span_keys.add(span_key)
                    spans.write(f"{coords[key]}_{stop}\t{chrom}\t{start}\t{stop}\t+\n")
    record = {"selection":"Every original splicing association on chr22, plus every genome-wide source record with an rsID present in either complete Indonesian table (S4 or S5). Unique (source locus, rsID); strata overlap. Coordinate queries are deduplicated by chromosome and one-based coordinate and retain a separate source-allele/rsID/association-count crosswalk.",
              "source_cells":cohort_audit, "unique_points":point_count, "source_allele_rsid_records":len(panel), "unambiguous_non_SNV_ref_spans":span_count,
              "P201":{"S4":s4_counts,"S5":s5_counts,"S7":audit7,"source_identity":source_identity}}
    (a.out/"STUDY-DATA.json").write_text(json.dumps(record,indent=2)+"\n")

if __name__ == "__main__":
    main()
