"""Test the published Figure 1g profile, and reproduce the combined Table 3 activity."""
import argparse
import csv
import json
import math
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET

from study_signatures import WORKBOOK_SHA, checksum, normal_ranks, read_sheet, sheet_data


def prepare(workbook, out):
    if checksum(workbook) != WORKBOOK_SHA:
        raise ValueError("Changed P134 workbook")
    out.mkdir()
    with ZipFile(workbook) as book:
        strings = ["".join(x.itertext()) for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        patient = sheet_data(book,strings,4,"BCDE")
        cells = {k:x[0] for k,x in sheet_data(book,strings,5,"B").items()}
        cols = [dict(read_sheet(book,4,strings))[3][k] for k in "BCD"]
    stouffer = max(abs(sum(x[:3])/math.sqrt(3) - x[3]) for x in patient.values())
    order = sorted(patient, key=lambda k:(patient[k][3], k))
    chosen = [(k,-1) for k in order[:25]] + [(k,1) for k in order[-25:]]
    z = normal_ranks(cells)
    hits = [(k,s) for k,s in chosen if k in z]
    if not hits:
        raise ValueError("No measured regulatory proteins")
    nes = sum(s*z[k] for k,s in hits)/math.sqrt(len(hits))
    with (out/"expression.tsv").open("x") as f:
        f.write("gene\tMAPK_cell_line_activity\n")
        for k,v in cells.items():
            f.write(f"{k}\t{v:.17g}\n")
    with (out/"regulon.tsv").open("x") as f:
        f.write("network\tregulator\ttarget\ttfmode\tlikelihood\n")
        for k,s in chosen:
            f.write(f"patient\tMAPK\t{k}\t{s}\t1\n")
    return dict(paper_figure="1g", page=2228, selected_per_tail=25, patients_table3_rows=len(patient),
                cells_table4_rows=len(cells), measured_selected=len(hits),
                missing_selected=[k for k,_ in chosen if k not in z], independent_nes=nes,
                independent_es=nes/math.sqrt(len(hits)), two_sided_normal_p=math.erfc(abs(nes)/math.sqrt(2)),
                published_nes=6.02, published_p=1.8e-9, delta_from_figure=nes-6.02,
                maximum_table3_stouffer_error=stouffer, table3_component_column_labels=cols,
                figure_caption_method="Two-sided enrichment analysis with 1,000 permutations",
                input_expression_sha256=checksum(out/"expression.tsv"), input_regulon_sha256=checksum(out/"regulon.tsv"))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    r=prepare(args.workbook,args.out)
    with (args.out/"figure1g.json").open("x") as f:
        json.dump(r,f,indent=2)
        f.write("\n")
