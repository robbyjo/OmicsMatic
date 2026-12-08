"""Recover published P145 Figure 6b bars and anonymous replicate proportions from the original peer-reviewed PDF."""
import argparse
import csv
import hashlib
import json
import statistics
from pathlib import Path

import pymupdf

GROUPS = ["NPCs", "Excitatory neurons", "Inhibitory neurons", "Astrocytes", "VLMCs"]
CONDITIONS = ["shNT", "shPLCG2", "WT", "R953star"]
FDR = {"Excitatory neurons": {"shPLCG2": 0.001, "R953star": 0.05},
       "Inhibitory neurons": {"shPLCG2": 0.001, "R953star": 0.01},
       "VLMCs": {"shPLCG2": 0.001}}


def extract(pdf, private):
    private.mkdir(parents=True, exist_ok=True)
    page = pymupdf.open(pdf)[9]
    draws = page.get_drawings()
    ticks, bars, points = [], [], []
    for d in draws:
        r, items = d["rect"], d["items"]
        if d["type"] == "s" and len(items) == 1 and items[0][0] == "l" and 303.64 < r.x0 < 303.66 and 2.24 < r.width < 2.26 and 75 < r.y0 < 156:
            ticks.append(r.y0)
        if 307 < r.x0 < 473 and 68 < r.y0 < 155.6:
            if d["type"] == "f" and items[0][0] == "re" and 4.58 < r.width < 4.60:
                bars.append(((r.x0 + r.x1) / 2, r.y0))
            if d["type"] in ("f", "fs") and d["fill"] == (0., 0., 0.) and len(items) == 4 and all(i[0] == "c" for i in items) and 2.21 < r.width < 2.24:
                points.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
    assert len(ticks) == 4 and len(bars) == 20 and len(points) == 70
    ticks.sort(reverse=True)
    units = (ticks[0] - ticks[3]) / .60
    assert max(abs(t - (ticks[0] - .2*i*units)) for i,t in enumerate(ticks)) < .0001
    bars.sort()
    by_bar = [[] for _ in bars]
    for x,y in points:
        nearest = min(range(len(bars)), key=lambda i: abs(bars[i][0]-x))
        assert abs(bars[nearest][0]-x) < 1 and bars[1][0]-bars[0][0] > 7
        by_bar[nearest].append((ticks[0]-y)/units)
    profiles, data = [], []
    for k, ((x,y), vals) in enumerate(zip(bars, by_bar)):
        cond, group = CONDITIONS[k%4], GROUPS[k//4]
        vals.sort()
        assert len(vals) == (3 if k%4 < 2 else 4)
        bar, average = (ticks[0]-y)/units, statistics.mean(vals)
        profiles.append(dict(group=group,condition=cond,observations=len(vals),bar_fraction=bar,
                             mean_digitized_fraction=average,sd_digitized_fraction=statistics.stdev(vals),
                             abs_mean_bar_difference=abs(average-bar)))
        for i,v in enumerate(vals, 1):
            data.append((group,cond,i,v))
    with (private/"P145-published-points.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["cell_group","condition","anonymous_rank_within_group_condition","proportion"])
        w.writerows(data)
    for name, conditions in (("shRNA", CONDITIONS[:2]), ("genetic", CONDITIONS[2:])):
        with (private/f"P145-inhibitory-{name}.tsv").open("w") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(["sample","cell_group","proportion","condition"])
            for group,cond,i,v in data:
                if group == "Inhibitory neurons" and cond in conditions:
                    # Prefixes give R's default factor ordering the published reference level.
                    level = ("A_" if cond == conditions[0] else "B_") + cond
                    for g, value in (("inhibitory",v), ("complement",1-v)):
                        w.writerow([f"{cond}_anon_{i}",g,format(value,".17g"),level])
    return dict(status="PASS",source="PMC13553309.1.pdf Figure 6b (PDF page 10)",
                doi="10.1038/s41588-026-02709-5",pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),
                biological_conditions=CONDITIONS,nuclei_reported=140163,biological_cultures_reported=14,
                graphic=dict(bars=len(bars),circle_markers=len(points),axis_ticks_percent=[0,20,40,60],
                             max_abs_bar_minus_anonymous_marker_mean=max(row["abs_mean_bar_difference"] for row in profiles)),
                summaries=profiles,published_FDR_star_bounds=FDR,
                interpretation="Each plotted vector circle represents a culture within one named group and condition. Subgroup-level ranks cannot recover dates, cell counts, or cross-cell-group pairing. Sensitivity tables pair each inhibitory fraction with its within-culture mathematical complement. Original Figure 6b fits adjusted for experimental date; numeric full-model FDRs and dates are unreported.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("pdf",type=Path)
    ap.add_argument("private",type=Path)
    ap.add_argument("out",type=Path)
    args = ap.parse_args()
    args.out.write_text(json.dumps(extract(args.pdf,args.private),indent=2)+"\n")
