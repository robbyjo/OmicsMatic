"""Verify every native clade and population count against independently segmented published figure pixels."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(java, jar, work, data, oracle, name, selected):
    out = work / name
    focus = work / (name + "-focus.txt")
    focus.write_text("\n".join(selected) + "\n", encoding="utf8")
    inputs = [data / (name + suffix) for suffix in [".nwk", "-counts.tsv"]]
    subprocess.run([java, "-jar", str(jar), "finestructure", "clade-counts", "--tree", str(inputs[0]),
                    "--counts", str(inputs[1]), "--focus", str(focus), "--out", str(out)], check=True)
    summary = json.loads((out / "summary.json").read_bytes())
    emitted = rows(out / "clades.tsv")
    populations = defaultdict(dict)
    for record in rows(out / "results.tsv"):
        groups = populations[int(record["node"])]
        assert record["population"] not in groups
        groups[record["population"]] = int(record["count"])
    children = defaultdict(list)
    for row in emitted:
        if row["parent"] != "":
            children[int(row["parent"])].append(int(row["node"]))
    memberships = {}
    expected = {tuple(r["leaves"]): r["members"] for r in oracle}
    for row in reversed(emitted):
        i = int(row["node"])
        group = tuple(leaf for child in children[i] for leaf in memberships[child]) if children[i] else (row["label"],)
        assert group[0] == row["first_leaf"] and group[-1] == row["last_leaf"]
        assert int(row["leaves"]) == len(group) and expected[group] == populations[i]
        assert int(row["individuals"]) == sum(expected[group].values())
        assert int(row["focus_individuals"]) == sum(expected[group].get(k, 0) for k in selected)
        memberships[i] = group
    assert len(expected) == len(memberships) == summary["nodes"] and set(expected) == set(memberships.values())
    root = next(r for r in emitted if not r["parent"])
    overall = populations[int(root["node"])]
    assert (len(overall), sum(overall.values()), len(memberships[int(root["node"])])) == (summary["populations"],summary["individuals"],summary["leaves"])
    focus_leaves = {k[0] for k,v in expected.items() if len(k)==1 and set(selected).intersection(v)}
    mrca = min((k for k in expected if focus_leaves.issubset(k)), key=len)
    assert mrca == memberships[summary["focus_node"]]
    assert {r["population"]:(int(r["count"]),r["requested"]) for r in rows(out / "focus.tsv")} == {
        k:(n,str(k in selected).lower()) for k,n in expected[mrca].items()}
    assert summary["focus_leaves"] == len(mrca) and summary["focus_clade_individuals"] == sum(expected[mrca].values())
    assert summary["focus_individuals"] == sum(overall[k] for k in selected)
    return dict(summary=summary, selected_populations=selected, focus_clade_population_counts=expected[mrca],
                native_nodes_compared=len(memberships), native_positive_population_counts_compared=sum(map(len,expected.values())),
                native_leaf_partitions_exact=True, native_all_clade_counts_exact=True, focus_exact=True,
                tree_sha256=digest(inputs[0]), population_counts_sha256=digest(inputs[1]))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ["jar","figures","oracle","work","receipt"]:
        parser.add_argument("--"+k, type=Path, required=True)
    parser.add_argument("--java",default="java")
    args=parser.parse_args()
    args.work.mkdir(parents=True,exist_ok=False)
    source=json.loads(args.oracle.read_bytes())
    result={"status":"PASS","jar_sha256":digest(args.jar),"figure_oracle_sha256":digest(args.oracle)}
    for key,name,selected in [("P180","P180-S10",["CA","WA","EA","Sasun"]),("P041","P041-ED4A",["Tiwi-Bathurst","Tiwi-Melville"])]:
        panel=dict(source[key])
        oracle=panel.pop("oracle")
        result[key]=dict(panel,native=check(args.java,args.jar,args.work,args.figures,oracle,name,selected))
    args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8",newline="\n")


if __name__=="__main__":
    main()
