"""Check every binary cell against an independent ICD tree walk on the character-code, ALL control."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.reader(f,delimiter="\t"))


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def verify(input_matrix, dictionary, out, cutoff, minimum):
    dh,*dr=read(dictionary)
    dictionaries=[dict(zip(dh,row,strict=True)) for row in dr]
    code_to_node={d["coding"]:d["node_id"] for d in dictionaries}
    node_to_code={d["node_id"]:d["coding"] for d in dictionaries}
    parents={d["node_id"]:d["parent_id"] for d in dictionaries}
    assert len(dictionaries)==len(code_to_node)==len(node_to_code)
    _,*rows=read(input_matrix)
    positives=[]
    masked=0
    for row in rows:
        codes=set()
        for val in row[1:]:
            if not val or val=="NA":
                continue
            if val not in code_to_node:
                masked+=1
                continue
            node=code_to_node[val]
            route=set()
            while node!="0":
                assert node not in route
                route.add(node); codes.add(node_to_code[node]); node=parents[node]
        positives.append(codes)
    expected=Counter(x for codes in positives for x in codes)
    n=len(rows)
    expected={k:v for k,v in expected.items() if v>=cutoff and n-v>=cutoff and n>=minimum}
    header,*actual_rows=read(out/"phenotypes.tsv")
    # PEACOK removes literal spaces from the identifier before appending the meaning.
    by_label={key.replace(" ",""):key for key in expected}
    assert len(by_label)==len(expected)
    codes=[by_label[col.split("#",2)[1]] for col in header[1:]]
    assert set(codes)==set(expected) and len(codes)==len(expected)
    checks=0
    for idx,(src,row) in enumerate(zip(rows,actual_rows,strict=True)):
        assert row[0]==src[0]
        for c,value in zip(codes,row[1:],strict=True):
            assert value==("1" if c in positives[idx] else "0"),(c,idx)
            checks+=1
    labels,*counts=read(out/"counts.tsv")
    assert labels==["phenotype","cases","controls","missing"]
    for i,row in enumerate(counts):
        assert row[0]==header[i+1]
        total=expected[codes[i]]
        assert [int(x) for x in row[1:]]==[total,n-total,0]
    return {"input_rows":n,"original_traits":len(codes),"membership_comparisons":checks,
            "total_positive_memberships":sum(expected.values()),"cells_with_differences":0,
            "ignored_nondictionary_observations":masked,"matrix_sha256":sha(out/"phenotypes.tsv"),
            "counts_sha256":sha(out/"counts.tsv"),"source_input_sha256":sha(input_matrix),
            "dictionary_sha256":sha(dictionary),"group_minimum":cutoff,"total_minimum":minimum}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("input","dictionary","results"):
        ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--min-group",type=int,required=True)
    ap.add_argument("--min-total",type=int,required=True)
    a=ap.parse_args()
    print(json.dumps(verify(a.input,a.dictionary,a.results,a.min_group,a.min_total)))
