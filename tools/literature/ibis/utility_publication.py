"""Verify a release against the retained array results and test pedigree-based identity reconciliation."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from utility_compare import checksum, compare, execute


def publication(a):
    compare(a)
    root, out = a.work, a.out
    old = json.loads((root / "UTILITIES-COMPARISON.json").read_text())
    new = json.loads((out / "UTILITIES-COMPARISON.json").read_text())
    initial, final = old.pop("jar_sha256"), new.pop("jar_sha256")
    assert old == new
    inventory = json.loads(a.inventory.read_text())
    checked = []
    for name, spec in inventory.items():
        if not name.startswith("packaged/"):
            continue
        assert checksum(out / name) == spec["sha256"]
        checked.append(name)
    assert len(checked) == 17
    fam = a.original / "observed/cohort.fam"
    source = a.original / "direct/extended/ibis.seg"
    names = {}
    for line in fam.read_text().splitlines():
        family, iid = line.split()[:2]
        names[family + ":" + iid] = iid
    assert len(names) == len(set(names.values()))
    bare = out / "individual-labels.seg"
    with bare.open("w") as f:
        for line in source.read_text().splitlines():
            fields = line.split()
            fields[:2] = [names[name] for name in fields[:2]]
            f.write("\t".join(fields)+"\n")
    for case, flags in [("unmapped",[]),("matched",["--fam",fam])]:
        target = out / case
        execute(["java","-jar",a.jar,"ibis","evaluate","--no-config","--truth",source,"--calls",bare,"--out",target,*flags], out / (case+".log"))
        with (target/"metrics.tsv").open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        for direction in ["recall","precision"]:
            selected=[r for r in rows if r["metric"]==direction]
            n=sum(int(r["segments"]) for r in selected)
            assert n==56 and sum(int(r["matched"]) for r in selected)==(n if flags else 0)
        if not flags:
            assert "Zero common sample-pair" in (target/"WARNINGS.md").read_text()
    receipt=dict(status="PASS",jar_sha256=final,first_verified_jar=initial,matched_archived_scientific_products=len(checked),
                 measures="All map, kinship, thinning, directional overlap and comparator values reproduced.",
                 fam_crosswalk=dict(cohort=23,original_segments=56,unmapped_matches_in_each_direction=0,
                                    mapped_matches_in_each_direction=56,unmapped_warning_present=True))
    (out/"UTILITIES-PUBLICATION.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["work","out","jar","bin-dir","original","inventory"]:
        p.add_argument("--"+name,type=Path,required=True)
    publication(p.parse_args())
