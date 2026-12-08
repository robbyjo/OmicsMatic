"""Compare all 207 published sample SNP counts with the unmodified public genotype deposit."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
from statistics import median

import numpy as np

from study_prepare import OMIX,read_book

def main(root):
    meta,pairs=read_book(root/"table.xlsx")
    ids=[line.split()[0] for line in (OMIX/"OMIX007494-05.ind").read_text().splitlines()]
    matches={r[2]:r for r in meta if r[2] in ids}
    extras=[r for r in meta if r[2] not in ids]
    assert len(ids)==len(matches)==207 and len(extras)==6 and all(r[2] is None for r in extras)
    assert any(str(r[0]).startswith("(b) Alleles were determined using the damage-restricted library.") for r in extras)
    g=np.memmap(OMIX/"OMIX007494-01.geno",dtype=np.uint8,mode="r").reshape(-1,208)
    calls=np.count_nonzero(g[:,:-1]!=ord("9"),axis=0)
    differences={"unannotated":[],"damage_restricted_library":[]}
    by_name={}
    for i,name in enumerate(ids):
        row=matches[name]
        count=re.fullmatch(r"(\d+)(\(b\))?",str(row[9]))
        assert count
        group="damage_restricted_library" if count[2] else "unannotated"
        delta=int(calls[i])-int(count[1])
        differences[group].append(delta)
        by_name[row[0]]=(group,delta)
    differences["all"]=[*differences["unannotated"],*differences["damage_restricted_library"]]
    def summarize(a):
        return dict(samples=len(a),exact=sum(x==0 for x in a),lower_in_deposit=sum(x<0 for x in a),
                    higher_in_deposit=sum(x>0 for x in a),minimum_difference=min(a),
                    maximum_difference=max(a),median_absolute_difference=median([abs(x) for x in a]))
    row=pairs[98-3]
    labels={v for r in pairs for v in r[:2]}
    return dict(status="PASS",one_to_one_sample_map=True,workbook_rows_after_heading=213,genome_rows=207,footnote_rows=6,
        comparisons={k:summarize(v) for k,v in differences.items()},
        table_s3_original_labels=len(labels),distinct_s1_samples_after_explicit_split=len({x for v in labels for x in v.split("/")}),
        row98_sample_level_SNP_count_check=[dict(sample_position_in_pair=i,source_annotation=by_name[v][0],deposit_minus_S1_call_count=by_name[v][1]) for i,v in enumerate(row[:2],1)],
        sample_group_annotations=dict(Counter("kinship_only" if r[3]=="Used for kinship analysis" else "unassigned" if r[3]=="–" else "named_group" for r in matches.values())),
        interpretation="S1 marks 19 SNP counts as called using a damage-restricted library. The deposit does not identify all intermediate library/individual selections used in the published kinship tables; the observed count differences are retained.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();r=main(a.root)
    with a.out.open("x") as f:json.dump(r,f,indent=2);f.write("\n")
