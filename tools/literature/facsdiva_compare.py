"""Compare saved tube statistics and event memberships on the public PE_2 experiment."""
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(root):
    xml = ET.parse(root/"PE_2.xml")
    rows = table(root/"counts/results/populations.tsv")
    expected = {}
    for specimen in xml.findall("./experiment/specimen"):
        for tube in specimen.findall("tube"):
            gates = {g.get("fullname"):g for g in tube.findall("gates/gate")}
            for path,g in gates.items():
                parent = g.findtext("parent") or path
                n = int(g.findtext("num_events"))
                p = int(gates[parent].findtext("num_events"))
                total = int(gates["All Events"].findtext("num_events"))
                key = (specimen.get("name"),tube.get("name"),path)
                expected[key] = (n,100*n/p if p else None,100*n/total if total else None)
    assert len(expected)==len(rows)==58
    def number(x):
        return None if x=="NA" else float(x)
    for r in rows:
        key = (r["specimen"],r["tube"],r["population"])
        assert expected.pop(key)==(int(r["saved_count"]),number(r["saved_percent_parent"]),number(r["saved_percent_total"]))
    assert not expected
    profiles = {}
    for profile,prefix in [("recorded","direct"),("swapped","swapped")]:
        path = root/profile/"results"
        groups = defaultdict(list)
        for r in table(path/"membership.tsv"):
            groups[r["population"]].append(int(r["event_index"]))
        rcounts = table(path/"populations.tsv")
        for i,r in enumerate(rcounts,1):
            direct = [int(x) for x in (root/f"{prefix}-{i}.txt").read_text().splitlines()]
            assert direct == groups[r["population"]] and len(direct)==int(r["recomputed_count"])
        subgroup = defaultdict(list)
        for r in table(root/("scatter-"+profile)/"results/membership.tsv"):
            subgroup[r["population"]].append(int(r["event_index"]))
        assert len(subgroup)==2
        for path,ids in subgroup.items():
            assert groups[path]==ids
        profiles[profile] = dict(saved_counts=[int(r["saved_count"]) for r in rcounts],
                                  replay_counts=[int(r["recomputed_count"]) for r in rcounts],
                                  native_scatter_counts=list(map(len,subgroup.values())),
                                  all_replay_memberships_equal_direct=True, native_scatter_memberships_equal_direct=True)
    assert profiles["recorded"]["replay_counts"] != profiles["swapped"]["replay_counts"]
    failures={}
    for case,status in [("unknown-tube",2),("missing-r",3),("missing-package",3),("fluorescence",2),("wrong-fcs",2)]:
        folder=root/case
        assert int((root/(case+".exit")).read_text())==status
        assert not (folder/"results").exists() and (folder/"WARNINGS.md").stat().st_size
        failures[case]=status
    with (root/"omicsmatic-0.4.1.jar").open("rb") as f:
        jar=hashlib.file_digest(f,"sha256").hexdigest()
    return dict(packaged_jar_sha256=jar, specimen_count=2, tube_count=len({(r["specimen"],r["tube"]) for r in rows}),
                saved_gate_rows=len(rows), saved_counts_and_percentages_equal=True, profiles=profiles,
                versions=(root/"recorded/results/versions.txt").read_text().splitlines(),negative_controls=failures)


if __name__=="__main__":
    print(json.dumps(compare(Path(sys.argv[1])),indent=2))
