"""Audit the P175 regional study matrices and write source-ordered marker positions."""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

REGIONS = {
    "BRCA1": ("17","rs799912"), "BRCA2": ("13","rs61947058"), "MLH1": ("3","rs7631605")
}
# ColorBrewer YlOrRd 9, reversed because LDheatmap expects the highest-LD color first.
PALETTE = ["#800026","#BD0026","#E31A1C","#FC4E2A","#FD8D3C","#FEB24C","#FED976","#FFEDA0","#FFFFCC"]


def matrix(path):
    with path.open(newline="",encoding="utf-8-sig") as src:
        rows = csv.reader(src)
        header = next(rows)
        names = header[1:]
        if header[0] or len(set(names)) != len(names):
            raise ValueError("Invalid square-matrix header")
        result = []
        for index, row in enumerate(rows):
            if index >= len(names) or row[0] != names[index] or len(row) != len(header):
                raise ValueError("Inconsistent square-matrix axes")
            result.append([None if cell == "" else float(cell) for cell in row[1:]])
    if len(result) != len(names):
        raise ValueError("Incomplete matrix")
    return names, result


def scan(refs, out):
    out.mkdir(parents=True,exist_ok=False)
    with (out/"palette.txt").open("x") as f:
        f.write("\n".join(PALETTE)+"\n")
    files = sorted(refs.glob("*LDmtx.csv"))
    if len(files) != 8:
        raise ValueError("Expected the complete frozen matrix set")
    tables = {p.stem:matrix(p) for p in files}
    wanted = {s for names,values in tables.values() for s in names if not s.startswith("chr")}
    wanted.update(anchor for chrom,anchor in REGIONS.values())
    coords = defaultdict(list)
    with (refs/"TWB_LRT_results_all_variants.csv").open(newline="") as f:
        for total_lrt,row in enumerate(csv.DictReader(f),1):
            if row["ID"] in wanted:
                coords[row["ID"]].append((row["CHROM"],int(row["POS"])))
    profiles = {}
    for stem,(names,values) in tables.items():
        gene,part,*rest=stem.split("_")
        chrom = REGIONS[gene][0]
        positions = []
        for name in names:
            if part=="wgs":
                c,pos = name.split("_")
                record = [(c.removeprefix("chr"),int(pos))]
            else:
                record = coords[name]
            if len(record)!=1 or record[0][0]!=chrom:
                raise ValueError("Missing, ambiguous or wrong-chromosome marker coordinate")
            positions.append(record[0][1])
        if any(b<a for a,b in zip(positions,positions[1:])):
            raise ValueError("Published axes are not position-ordered")
        missing = finite = 0
        for i,row in enumerate(values):
            if row[i]!=1:
                raise ValueError("Unexpected diagonal")
            for j in range(i+1,len(row)):
                x = row[j]
                if x!=values[j][i]:
                    raise ValueError("Asymmetric value or asymmetric missingness")
                if x is None:
                    missing+=1
                elif math.isfinite(x) and 0<=x<=1:
                    finite+=1
                else:
                    raise ValueError("Unsupported LD value")
        target=out/stem
        target.mkdir()
        with (target/"positions.tsv").open("x",newline="") as dest:
            writer=csv.writer(dest,delimiter="\t",lineterminator="\n")
            writer.writerow(["marker","position"])
            writer.writerows(zip(names,positions))
        profiles[stem]=dict(variants=len(names),upper_pairs=finite+missing,finite=finite,missing=missing,
                            diagonal_ones=len(names),symmetric_including_missing=True,chromosome=chrom,
                            adjacent_coordinate_ties=sum(a==b for a,b in zip(positions,positions[1:])),
                            start=positions[0],end=positions[-1],span_bp=positions[-1]-positions[0],
                            coordinates="WGS marker ID" if part=="wgs" else "Unique released LRT table ID")
    candidate = {}
    anchors = {}
    for gene,(chrom,anchor) in REGIONS.items():
        small, = [n for n in tables if n.startswith(gene+"_") and "candi" in n]
        array, = [n for n in tables if n.startswith(gene+"_genotyping")]
        names,values = tables[small]
        allnames,allvalues = tables[array]
        idx = [allnames.index(n) for n in names]
        tests=[values[i][j]==allvalues[idx[i]][idx[j]] for i in range(len(idx)) for j in range(i+1,len(idx))]
        if not all(tests):
            raise ValueError("Candidate submatrix differs")
        candidate[gene]=dict(markers=len(idx),pairs_matched=sum(tests))
        fp=refs/(gene+"_wgs_iSAFE_r2_"+anchor+".csv")
        with fp.open(newline="") as f:
            rows=list(csv.DictReader(f))
        vector={"chr"+r["chr"]+"_"+r["POS"]:float(r["r2_"+anchor]) if r["r2_"+anchor] else None for r in rows}
        if len(vector)!=len(rows):
            raise ValueError("Anchor table position is ambiguous")
        info=dict(anchor=anchor,rows=len(rows),unit_r2_positions=sum(x==1 for x in vector.values()))
        wgs=[n for n in tables if n.startswith(gene+"_wgs")]
        if wgs:
            wn,wv=tables[wgs[0]]
            if set(wn)!=set(vector):
                raise ValueError("Anchor table and square matrix variant sets differ")
            if len(coords[anchor])==1:
                c,p=coords[anchor][0]
                key="chr"+c+"_"+str(p)
                method="Anchor coordinates independently mapped by the authors' genotyping summary."
            else:
                perfect=[k for k,x in vector.items() if x==1]
                if len(perfect)!=1:
                    raise ValueError("No identifiable anchor for this comparison")
                key=perfect[0]
                method="Used the sole recorded unit-r-squared position as the putative anchor."
            vals=wv[wn.index(key)]
            paired=sum(v==vector[k] for k,v in zip(wn,vals))
            if paired!=len(wn):
                raise ValueError("The purported anchor row differs from its separately released vector")
            info.update(anchor_key=key,mapped_by=method,square_row_fields_matched=paired)
        else:
            info["availability"]="The release provides an anchor vector and an array-based square matrix for BRCA1. A WGS square matrix was unavailable."
        anchors[gene]=info
    return dict(status="PASS",released_lrt_table_data_rows=total_lrt,article_reported_array_variants=509817,
                profiles=profiles,candidate_submatrices=candidate,anchor_vectors=anchors,
                unique_upper_pairs=sum(v["upper_pairs"] for v in profiles.values()),
                finite_upper_pairs=sum(v["finite"] for v in profiles.values()),
                missing_upper_pairs=sum(v["missing"] for v in profiles.values()))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    rec=scan(args.refs,args.out)
    with (args.out/"STUDY-MATRICES.json").open("x") as f:
        json.dump(rec,f,indent=2);f.write("\n")
    print(len(rec["profiles"]),"matrices;",rec["unique_upper_pairs"],"including",rec["missing_upper_pairs"],"missing pairs.")
