"""Compare published xGen assignments and the four journal kit panels as genomic intervals."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

NS="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def table(path):
    with ZipFile(path) as z:
        shared=["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml")).findall(NS+"si")]
        rows=[]
        header={}
        for _,row in ET.iterparse(z.open("xl/worksheets/sheet1.xml"),events=("end",)):
            if row.tag!=NS+"row":
                continue
            cells={}
            for c in row.findall(NS+"c"):
                raw=c.findtext(NS+"v")
                if raw is None:
                    continue
                col=re.match("[A-Z]+",c.attrib["r"])[0]
                cells[col]=shared[int(raw)] if c.get("t")=="s" else raw
            if row.get("r")=="5":
                header={v:k for k,v in cells.items()}
                assert set(("Chrom","start","end","exon_group")).issubset(header)
            elif header and cells.get(header["Chrom"],"").startswith("chr"):
                rows.append(tuple(cells[header[k]] for k in ("Chrom","start","end","exon_group")))
            row.clear()
    return rows


def groups(rows):
    focal={r[3]:r[:3] for r in rows if r[0]=="chrY"}
    controls=[r for r in rows if r[0]!="chrY"]
    assert len(focal)==sum(r[0]=="chrY" for r in rows) and all(r[3] in focal for r in controls)
    pairs={(focal[r[3]],r[:3]) for r in controls}
    sizes=Counter(r[3] for r in controls)
    return set(focal.values()),pairs,dict(sorted(Counter(sizes[group] for group in focal).items()))


def profile(source,name,y,pairs,reference_y,reference_pairs):
    control=lambda p:{c for _,c in p}
    first=lambda p:{a for a,_ in p}
    missing=sorted(reference_y-y)
    extra=sorted(y-reference_y)
    summary=dict(model=name,eligible_controls=source,model_focal=len(y),model_pairs=len(pairs),
                 published_focal=len(reference_y),published_pairs=len(reference_pairs),
                 shared_focal=len(y&reference_y),published_focal_absent_from_model=missing,
                 model_focal_absent_from_published=extra,
                 shared_selected_autosomal_exons=len(control(pairs)&control(reference_pairs)),
                 shared_exact_y_control_pairs=len(pairs&reference_pairs),
                 published_pairs_absent_from_model=len(reference_pairs-pairs),
                 model_pairs_absent_from_publication=len(pairs-reference_pairs),
                 per_y_pairs_equal_for_shared_focal=sum(
                     {c for a,c in pairs if a==k}=={c for a,c in reference_pairs if a==k}
                     for k in y&reference_y))
    summary["published_groups_with_unreproduced_pairs"]=len(first(reference_pairs-pairs))
    return summary


def model(exons,pairs):
    units=read(exons)
    coord={r["id"]:(r["CHR"],r["start"],r["end"]) for r in units}
    selected={(coord[p["treated_id"]],coord[p["control_id"]]) for p in read(pairs)}
    return sum(r["chrY"]=="0" for r in units),{coord[r["id"]] for r in units if r["chrY"]=="1"},selected


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("--final-pairs",type=Path,required=True)
    p.add_argument("--missing-pairs",type=Path,required=True)
    p.add_argument("--native-final",type=Path,required=True)
    p.add_argument("--native-missing",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(); root=a.root; inputs=root/"empirical/inputs";source=root/"source"
    tables={}; published_y=published_pairs=None
    for i,kit in enumerate(("xGen v1","SureSelect v4","SureSelect v5","Agilent Custom v2"),2):
        sheet=table(source/f"mmc{i}.xlsx")
        y,pairs,distribution=groups(sheet)
        autosomal_rows=[r for r in sheet if r[0]!="chrY"]
        tables[kit]=dict(intervals=len(sheet),Y_rows=len(sheet)-len(autosomal_rows),distinct_Y_coordinates=len(y),
                         autosomal_rows=len(autosomal_rows),distinct_autosomal_coordinates=len({r[:3] for r in autosomal_rows}),
                         distinct_Y_control_pairs=len(pairs),repeated_Y_control_pairs=len(autosomal_rows)-len(pairs),
                         controls_per_y=distribution)
        if i==2:
            named=[r.split() for r in (source/"exome_capture_matched_intervals.groups.bed").read_text().splitlines()]
            plain=[r.split() for r in (source/"exome_capture_matched_intervals.bed").read_text().splitlines()]
            assert sheet==[tuple(r[:3]+r[4:5]) for r in named] and plain==[r[:3] for r in named]
            tables[kit]["tagged_bed_and_group_order_identical"]=True
            published_y,published_pairs=y,pairs
    n,y,pairs=model(inputs/"exons.tsv",inputs/"historical-pairs.tsv")
    hist=profile(n,"Authors' released R matching object",y,pairs,published_y,published_pairs)
    n,y,pairs=model(root/"empirical/final-y/exons.tsv",a.final_pairs)
    final=profile(n,"Re-execution with final Table S1 Y coordinates",y,pairs,published_y,published_pairs)
    assert model(root/"empirical/final-y/exons.tsv",a.native_final)==(n,y,pairs)
    n,y,pairs=model(root/"empirical/missing-counts/exons.tsv",a.missing_pairs)
    assert model(root/"empirical/missing-counts/exons.tsv",a.native_missing)==(n,y,pairs)
    sensitivity=profile(n,"Final Y and all observed counts <=10, retaining missing gain/loss observations",
                        y,pairs,published_y,published_pairs)
    assert sensitivity["shared_exact_y_control_pairs"]==sensitivity["model_pairs"]==len(published_pairs)==17031
    assert final["shared_exact_y_control_pairs"]==13368 and hist["shared_exact_y_control_pairs"]==12827
    key=lambda row:(row["CHR"],row["start"],row["end"])
    raw={key(row):row for row in read(source/"xgen_plus_spikein.GRCh38.mcas.count.bed")}
    eligible={key(r) for r in read(inputs/"exons.tsv") if r["chrY"]=="0"}
    excluded={c for _,c in published_pairs}-eligible
    missing_reason=Counter("gain_missing" if raw[c]["n_gain"]=="NA" else "loss_missing" for c in excluded)
    assert missing_reason=={"gain_missing":449,"loss_missing":418}
    assert all(sum(raw[c][v]=="NA" for v in ("n_gain","n_loss"))==1
               and all(raw[c][v]=="NA" or int(raw[c][v])<=10 for v in ("n_gain","n_loss")) for c in excluded)
    result=dict(status="PASS",jar_sha256=hashlib.file_digest(a.jar.open("rb"),"sha256").hexdigest(),
                journal_tables=tables,historical_model_vs_S1=hist,final_Y_fit_vs_S1=final,
                full_final_pairs_reproduced_by_both_engines=True, sensitivity_vs_S1=sensitivity,
                reason_for_867_final_controls_absent_from_released_script=dict(missing_reason),
                sensitivity_inputs=json.loads((root/"empirical/missing-counts/preparation.json").read_bytes()),
                final_y_inputs=json.loads((root/"empirical/final-y/preparation.json").read_bytes()),
                scope="The archived xGen fit and final published kit design are distinct source artifacts. The other three public kits have final exon group tables only in this release.")
    with a.out.open("x") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")
