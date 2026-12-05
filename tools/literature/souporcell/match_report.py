"""Summarize direct/Java comparisons without publishing donor calls or matrix contents."""
import argparse
import csv
import json
from pathlib import Path
import re

from match_compare import SOURCE

COMMIT = "12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e"


def report(controls, forward, reverse, description, changed_file):
    original = json.loads(controls.read_bytes())
    assert original["status"] == "passed" and original["sha256_original"] == SOURCE
    jar = original["jar_sha256"]
    result = dict(status="passed", jar_sha256=jar, original_commit=COMMIT, original_script_sha256=SOURCE,
                  scope="Original shared_samples.py against the native package. The empirical inputs are disjoint cell selections from one public four-donor Vireo benchmark and one original Souporcell fit.",
                  independent_reference="The expected cross-half mapping comes from explicit reversal of cluster labels after splitting observed cells; it provides a known cluster correspondence, not independent donor identity.",
                  empirical={}, controls=original["cases"])
    with description.open(encoding="utf-8") as f:
        assigned = sorted({int(line.split()[2]) for line in list(f)[1:] if line.split()[1]=="singlet"})
    assert len(assigned) == 4
    expected_pairs = set(zip(assigned,reversed(assigned)))
    for label, directory in [("forward",forward),("reverse",reverse)]:
        d=json.loads((directory/"comparison.json").read_bytes())
        assert d["jar_sha256"] == jar and d["source_sha256"] == SOURCE and d["status"] == "passed"
        with (directory/"packaged/results/candidates.tsv").open(encoding="utf-8") as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        leading = {(int(r["experiment1_cluster"]),int(r["experiment2_cluster"])) for r in rows[:4]}
        count=len(leading.intersection(expected_pairs))
        assert count==4
        info=(directory/"packaged/manifest.yaml").read_text(encoding="utf-8")
        numbers={name:int(re.search(r"(?m)^"+name+r": (\d+)$",info)[1]) for name in ("matched_locus_rows","depth_eligible_loci")}
        direct=(directory/"original-stdout.txt").read_text(encoding="utf-8")
        assert int(re.search(r"(?m)^locus1 matchset (\d+)$",direct)[1])==numbers["matched_locus_rows"]
        result["empirical"][label]=dict(matched_loci=numbers["matched_locus_rows"], depth_eligible_loci=numbers["depth_eligible_loci"],
                                        known_top_four_cluster_pairs_recovered=count,
                                        **{k:v for k,v in d.items() if k not in ("jar_sha256","status","source_sha256")})
    changed = json.loads(changed_file.read_bytes())
    assert changed["jar_sha256"] == jar and changed["exit"] == 2 and changed["both_hash_snapshots_present"]
    assert changed["visible_warning"] and changed["failed_manifest"] and changed["scientific_results_absent"]
    result["changed_input"] = changed
    return result


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--controls",type=Path,required=True)
    cli.add_argument("--forward",type=Path,required=True)
    cli.add_argument("--reverse",type=Path,required=True)
    cli.add_argument("--clusters",type=Path,required=True)
    cli.add_argument("--changed",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    args=cli.parse_args()
    if args.out.exists():
        raise ValueError("Select a new receipt path")
    args.out.write_text(json.dumps(report(args.controls,args.forward,args.reverse,args.clusters,args.changed),indent=2)+"\n",encoding="utf-8")
