"""Read the P216 journal workbooks, audit the capture panels and GWAS tables, and export the V5 panel."""
import argparse
import csv
import hashlib
import json
import re
import statistics
import zipfile
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
PANELS = ["xGen v1", "SureSelect v4", "SureSelect v5", "Agilent Custom v2"]
METHODS = ["MosCoverY", "PAR-LOY", "mLRRY"]
CITED = "rs56349439"


def workbook(path):
    with zipfile.ZipFile(path) as z:
        strings = []
        if "xl/sharedStrings.xml" in z.namelist():
            strings = ["".join(si.itertext()) for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("s:si", NS)]
        root = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    for r in root.findall(".//s:row", NS):
        values = []
        for c in r.findall("s:c", NS):
            letter = re.match(r"[A-Z]+", c.get("r")).group()
            column = 0
            for char in letter:
                column = 26 * column + ord(char) - 64
            while len(values) < column:
                values.append("")
            raw = c.findtext("s:v", "", NS)
            if c.get("t") == "s":
                raw = strings[int(raw)]
            elif c.get("t") == "inlineStr":
                raw = "".join(c.find("s:is", NS).itertext())
            values[column-1] = raw
        yield values


def capture(rows):
    panel = []
    for r in rows:
        if not r or not re.fullmatch(r"chr(?:[0-9]+|Y)", r[0]):
            continue
        if len(r) >= 5 and r[4]:
            chrom, start, end, flag, group = r[:5]
        else:
            chrom, start, end, group = r[:4]
            flag = int(chrom == "chrY")
        assert int(flag) == int(chrom == "chrY") and 0 <= int(start) < int(end)
        panel.append((chrom, int(start), int(end), int(flag), int(group)))
    return panel


def panel_summary(rows):
    ys = [r for r in rows if r[3]]
    controls = [r for r in rows if not r[3]]
    y_groups = {r[4] for r in ys}
    assert len(ys) == len(y_groups) and set(r[4] for r in controls) <= y_groups
    by_group = Counter(r[4] for r in controls)
    return {"interval_rows": len(rows), "y_rows": len(ys), "autosomal_rows": len(controls),
            "distinct_autosomal_intervals":len({r[:3] for r in controls}),
            "histogram_controls_per_y": dict(sorted(Counter(by_group[k] for k in y_groups).items())),
            "unmatched_y": [list(r) for r in ys if by_group[r[4]] == 0]}


def write_panel(stage, panel):
    fai = stage / "ref" / "Homo_sapiens_assembly38.fasta.fai"
    chrom_rank = {l.split()[0]: i for i, l in enumerate(fai.read_text().splitlines())}
    panel = sorted(panel, key=lambda r: (chrom_rank[r[0]], r[1], r[2], r[4]))
    supported = {r[4] for r in panel if not r[3]}
    for name, data in [("v5", panel), ("v5-supported", [r for r in panel if r[4] in supported])]:
        for suffix, width in [("bed", 3), ("groups.bed", 5)]:
            output=stage / f"{name}.{suffix}"
            lines="".join("\t".join(map(str,r[:width]))+"\n" for r in data)
            if output.exists():
                if output.read_text()!=lines: raise ValueError("Existing capture panel differs: "+output.name)
            else:
                output.write_text(lines)


def gwas(rows):
    head = rows[1]
    records = [dict(zip(head, r)) for r in rows[2:] if len(r) >= 14 and re.fullmatch(r"rs[0-9]+", r[1])]
    assert len(records) == len(set(r["SNP"] for r in records))
    sel = next((r for r in records if r["SNP"] == CITED), None)
    smallest = min(records, key=lambda r: float(r["p"]))
    fields = ["Chr", "SNP", "bp", "refA", "b", "se", "p", "bJ", "bJ_se", "pJ", "n"]
    def numeric(r):
        if r is None: return None
        return {k: (int(r[k]) if k in ["bp","n"] else float(r[k]) if k in ["b","se","p","bJ","bJ_se","pJ"] else r[k]) for k in fields}
    nearby = [r for r in records if r["Chr"] == "14" and abs(int(r["bp"]) - 101168739) <= 100000]
    return {"deposited_rows":len(records), "excluding_numeric_chr25":sum(r["Chr"] != "25" for r in records),
            "chr25_rows":[numeric(r) for r in records if r["Chr"] == "25"],
            "marginal_p_below_5e_8":sum(float(r["p"]) < 5e-8 for r in records),
            "joint_p_below_5e_8":sum(float(r["pJ"]) < 5e-8 for r in records),
            "cited_variant":numeric(sel), "cited_variant_marginal_p_rank":None if sel is None else 1+sum(float(r["p"])<float(sel["p"]) for r in records),
            "same_chromosome_within_100kb_of_cited_coordinate":[numeric(r) for r in nearby],
            "smallest_marginal_p":numeric(smallest)}, {r["SNP"]:(r["Chr"],int(r["bp"]),r["refA"]) for r in records}


def analyze(stage, out):
    panels = {}; tables={}; risksets={}; venn={}
    for i in range(2,13):
        f=stage / f"mmc{i}.xlsx"
        rows=list(workbook(f))
        if i <= 5:
            panel=capture(rows[3:]);panels[PANELS[i-2]]=panel_summary(panel)
            if i==4:write_panel(stage,panel)
        elif i==6:
            # The age block contains the seven disjoint counts pictured in Figure 1C.
            venn = {r[0]:int(r[5]) for r in rows[4:11]}
            assert len(venn)==7 and all(v>0 for v in venn.values())
        elif i>=7:
            tag = "binary" if i<=9 else "quantitative"
            name=METHODS[(i-7)%3]
            findings,variants=gwas(rows)
            tables.setdefault(tag,{})[name]=findings
            risksets.setdefault(tag,{})[name]=variants
    intersections={}
    for tag,methods in risksets.items():
        keys=[set(methods[m]) for m in METHODS]
        overlaps={}
        for i,m in enumerate(METHODS):
            for j,n in enumerate(METHODS[:i]):
                common=keys[i]&keys[j]
                assert all(methods[m][s]==methods[n][s] for s in common)
                overlaps[m+" & "+n]=len(common)
        overlaps["all_three"]=len(set.intersection(*keys))
        intersections[tag]=overlaps
    expected={"binary":[36,50,23],"quantitative":[59,35,38]}
    for tag,counts in expected.items():
        for method,c in zip(METHODS,counts):
            t=tables[tag][method]
            assert (t["deposited_rows"] if tag=="binary" else t["excluding_numeric_chr25"])==c
    assert panels["SureSelect v5"]["y_rows"]==215 and len(panels["SureSelect v5"]["unmatched_y"])==1
    result=dict(status="PASS_WITH_SOURCE_DIFFERENCES",doi="10.1016/j.ajhg.2025.08.016",
                journal_matched_panels=panels, figure1c_disjoint_counts=venn, figure1c_union=sum(venn.values()),
                figure1c_method_totals={m:sum(v for k,v in venn.items() if m in k) for m in METHODS}, GWAS_tables=tables, aligned_exact_ID_intersections=intersections,
                main_text_locus_counts=expected,
                interpretation="The manuscript counts quantitatively match S9-S11 after exclusion of their numeric chromosome 25 row. The source does not describe why it was excluded. Different marker IDs within one locus cannot be assigned equal per-variant P values.")
    assert result["figure1c_method_totals"]=={"MosCoverY":11897,"PAR-LOY":21462,"mLRRY":11510}
    with out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage",required=True,type=Path);cli.add_argument("--out",required=True,type=Path)
    a=cli.parse_args();analyze(a.stage,a.out)
