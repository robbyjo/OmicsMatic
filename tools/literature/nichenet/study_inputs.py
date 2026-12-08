"""Extract the authentic mouse NicheNet panel scores, expression and four receiver contrasts."""
import argparse
from collections import Counter
import csv
import hashlib
from io import BytesIO
import json
import math
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

PANELS = {
    "F2h": (6, 6, 3, "WM3_WM4", "Mg2_Mg5"),
    "ED4k": (13, 5, 2, "dGM2", "neuron_8"),
    "ED4l": (13, 6, 3, "dGM2", "neuron_9"),
    "ED4s": (13, 8, 7, "vGM2", "endo_14"),
}


def rows(z, index):
    """Preserve sparse Excel column coordinates and ignore styled empty cells."""
    strings = []
    if "xl/sharedStrings.xml" in z.namelist():
        strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
    with z.open(f"xl/worksheets/sheet{index}.xml") as stream:
        for _, row in ET.iterparse(stream, events=["end"]):
            if not row.tag.endswith("}row"):
                continue
            cells = {}
            for cell in row:
                value = cell.findtext("{*}v")
                if cell.get("t") == "s":
                    value = strings[int(value)]
                elif cell.get("t") == "inlineStr":
                    value = "".join(cell.itertext())
                if value is not None:
                    cells[re.match(r"[A-Z]+", cell.get("r")).group()] = value
            if cells:
                yield int(row.get("r")), cells
            row.clear()


def save(path, header, table):
    with path.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(table)


def symbols(path, values):
    values = list(dict.fromkeys(values))
    path.write_text("".join(x + "\n" for x in values))
    return len(values)


def main(stage):
    refs = stage / "refs"
    output = stage / "analysis"
    output.mkdir(exist_ok=True)
    books = {i: ZipFile(next(refs.glob(f"*MOESM{i}_*xlsx"))) for i in (6, 11, 13, 14)}
    with ZipFile(next(refs.glob("*MOESM3_*.zip"))) as z:
        member = next(s for s in z.namelist() if "SupplData_3_" in s)
        with ZipFile(BytesIO(z.read(member))) as x:
            astro = list(rows(x, 1))
    cols = astro[0][1]
    effects = {v:k for k,v in cols.items()}
    assert len(astro) == 26107
    panel_stats = {}
    for panel, (book, score_sheet, de_sheet, sender, receiver) in PANELS.items():
        d = output / panel
        d.mkdir(exist_ok=True)
        data = list(rows(books[book], score_sheet))
        scores = []
        if panel == "F2h":
            mean, scaled = data[2:10], data[12:20]
            dups = []
            for (_, x), (_, y) in zip(mean, scaled):
                assert x["A"] == y["A"] and x["B"] == y["B"]
                exp = [float(x[k]) for k in "CDE"]
                rescaled = [(v - min(exp)) / (max(exp) - min(exp)) for v in exp]
                dups.extend(abs(p - float(y[k])) for p,k in zip(rescaled,"CDE"))
                scores.append((x["A"], "", "", x["B"], sender, receiver))
            panel_detail = dict(duplicated_score_blocks=len(scores), normalized_expression_cells=len(dups),
                                maximum_expression_normalization_error=max(dups),
                                worksheet_pearson_outside_figure_scale=sum(float(x[3])>.1 for x in scores))
        else:
            scores = [(r["A"],r["B"],r["C"],r["D"],r["E"],r["F"]) for _,r in data[2:]]
            panel_detail = dict(worksheet_sender_labels=sorted(set(x[4] for x in scores)),
                                worksheet_receiver_labels=sorted(set(x[5] for x in scores)))
        assert len(set(x[0] for x in scores)) == len(scores)
        save(d/"published.tsv",("ligand","auroc","aupr","pearson","source","target"),scores)
        symbols(d/"ligands.txt",(x[0] for x in scores))
        genes = []
        for _,r in list(rows(books[book], de_sheet))[1:]:
            genes.append((r["B"],float(r["C"]),float(r.get("D","nan")),float(r["F"])))
        assert len(genes)==26106
        sig = [x[0] for x in genes if x[2] > .25 and x[3] <= .05]
        save(d/"de.tsv",("gene","score","logfoldchanges","pvals_adj"),genes)
        symbols(d/"geneset.txt",sig)
        symbols(d/"background-tested.txt",(x[0] for x in genes))
        # A bounded alternative excludes uninformative tied zero contrasts and very negative logFC.
        # It does not identify the author's missing receiver expression list.
        approx = [x[0] for x in genes if (x[1] != 0 or x[2] != 0) and x[2] >= -15]
        symbols(d/"background-sensitivity.txt",approx)
        labels = {"F2h":("WM3","WM4"),"ED4k":("dGM2",),"ED4l":("dGM2",),"ED4s":("vGM2",)}[panel]
        measured = [r["A"] for _,r in astro[1:] if any(float(r[effects["MeanExp_"+v]])>0 for v in labels)]
        symbols(d/"senders.txt",measured)
        panel_stats[panel] = dict(published_ligands=len(scores),receiver_rows=len(genes), unique_receiver_labels=len({x[0] for x in genes}),
            missing_receiver_effects=sum(not math.isfinite(x[2]) for x in genes),
            numeric_receiver_labels=sum(bool(re.fullmatch(r"[0-9.]+", x[0])) for x in genes),
            significant_enriched_receiver_genes=len(sig),positive_mean_sender_rows=len(measured),positive_mean_sender_distinct_labels=len(set(measured)),
            sensitivity_background_genes=len(approx),worksheet=score_sheet,
            figure_sender=sender,figure_receiver=receiver,**panel_detail)
    counts = list(rows(books[11],2))[1:]
    activity = [r for _,r in counts]
    assert len(activity)==350
    summaries = {}
    for r in activity: summaries[r["A"]] = summaries.get(r["A"],0) + int(float(r["C"]))
    qc = {"samples":len(summaries),"total_cells_from_table":sum(summaries.values()),"sample_celltype_rows":len(activity)}
    contrasts = Counter(r["B"] for _,r in list(rows(books[14],1))[2:] if "C" in r)
    methods = dict(reported_samples=35,reported_cells=230620,named_nichenet_release=None,
        sender="Astrocytes; sender-subcluster-enriched ligands relative to all other cell types.",
        receiver="NMF selected subtype; enriched receiver genes against all expressed receiver genes.",
        numeric_detection_threshold=None,source_code_commit="d85ec36ca82bf22ef5cd6b48e7e68f3f9b73508a",
        executable_code_blobs_with_nichenet=0,age_days_after_injury=[0,3,7,28])
    rec=dict(status="PASS_WITH_SOURCE_DISCREPANCIES",panels=panel_stats,methods=methods,
        sample_census=qc,full_published_ligand_rows=sum(r["published_ligands"] for r in panel_stats.values()),
        activity_data="Three ED4 panels include AUROC, AUPR and Pearson; Fig2h includes the same eight Pearson values twice.",
        background_scope="The four receiver DE tables are complete. The original cell-to-subcluster map, detected-gene lists and historical prior version were not identified. Tested-gene and separately specified alternative backgrounds are sensitivities.",
        weights_scope="All panel-specific activity comparisons are conditioned on the ligands made public by the authors.",
        endo_discrepancy="Figure and worksheet title say vGM2; all 33 worksheet data rows say vGM3.")
    (stage/"STUDY-PUBLISHED.json").write_text(json.dumps(rec,indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",type=Path)
    main(p.parse_args().stage)
