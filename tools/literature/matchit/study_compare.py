"""Compare packaged MatchIt results to the authors' released unit and match matrix outputs."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def key_pairs(rows):
    values={(r["treated_id"],int(r["round"])):r for r in rows}
    if len(values)!=len(rows) or len({r["control_id"] for r in rows})!=len(rows):
        raise ValueError("Duplicate matching round or reused control")
    return values


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def subclass(code):
    return "" if code in ("NA","#NA","null",".","") else code


def compare(expected_units,expected_pairs,folder):
    unit_rows=table(folder/"units.tsv")
    units={r["id"]:r for r in unit_rows}
    pairs=key_pairs(table(folder/"pairs.tsv"))
    assert len(units)==len(unit_rows) and units.keys()==expected_units.keys()
    assert pairs.keys()==expected_pairs.keys()
    counts=Counter()
    largest=dict(distance=0.0,weights=0.0)
    for id_,ref in expected_units.items():
        obs=units[id_]
        counts["treatment_matches"]+=ref["treatment"]==obs["treatment"]
        counts["discard_matches"]+=ref["discarded"].lower()==obs["discarded"].lower()
        counts["subclass_matches"]+=subclass(ref["subclass"])==subclass(obs["subclass"])
        for field in ("weights","distance"):
            left,right=float(ref[field]),float(obs[field])
            assert math.isfinite(left) and math.isfinite(right)
            counts[field+"_within_tolerance"]+=math.isclose(left,right,abs_tol=1e-13,rel_tol=2e-12)
            largest[field]=max(largest[field],abs(left-right))
        counts["selected_unit_matches"]+=(float(ref["weights"])>0)==(float(obs["weights"])>0)
    for key,ref in expected_pairs.items():
        r=pairs[key]
        counts["control_id_matches"]+=r["control_id"]==ref["control_id"]
        counts["pair_subclass_matches"]+=r["subclass"]==ref["subclass"]
        counts["unit_subclass_conflicts_with_pair"]+=subclass(units[r["control_id"]]["subclass"])!=subclass(r["subclass"])
    obs_by_focal=Counter(k[0] for k in pairs)
    return dict(tested_units=len(units),tested_pairs=len(pairs),requested_slots=18400,
                realized_controls_per_y=dict(sorted(Counter(obs_by_focal.values()).items())),
                checks=dict(sorted(counts.items())),maximum_absolute_difference=largest,
                scientific_outputs_sha256={n:sha(folder/n) for n in ("units.tsv","pairs.tsv")})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path)
    p.add_argument("--engine",nargs=2,action="append",required=True,metavar=("LABEL","RESULT_DIR"))
    p.add_argument("--jar",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    folder=a.root/"empirical/inputs"
    expected={r["id"]:r for r in table(folder/"historical-units.tsv")}
    pairs=key_pairs(table(folder/"historical-pairs.tsv"))
    benchmarks={name:compare(expected,pairs,Path(path)) for name,path in a.engine}
    assert set(benchmarks)=={"native","4.5.5","4.6.0","4.7.2"}
    for name,r in benchmarks.items():
        v=r["checks"]
        assert r["tested_units"]==46169 and r["tested_pairs"]==18114
        assert v["treatment_matches"]==v["discard_matches"]==v["selected_unit_matches"]==v["distance_within_tolerance"]==46169
        assert v["control_id_matches"]==v["pair_subclass_matches"]==18114
        if name=="4.6.0":
            assert v["subclass_matches"]==28338 and v["unit_subclass_conflicts_with_pair"]==17831
            assert v["weights_within_tolerance"]<46169
        else:
            assert v["subclass_matches"]==v["weights_within_tolerance"]==46169 and v["unit_subclass_conflicts_with_pair"]==0
    result=dict(status="PASS",jar_sha256=sha(a.jar),
                input_sha256={n:sha(folder/n) for n in ("exons.tsv","historical-units.tsv","historical-pairs.tsv")},
                historical_settings={r["parameter"]:float(r["value"]) for r in table(folder/"historical-settings.tsv")},
                historical_model="Saved MosCoverY v1 MatchIt object. Historical MatchIt package version is unrecorded.",
                nominal_treated=184,nominal_controls=45985,discarded_controls=6514,comparisons=benchmarks,
                scope="Compare source-preserved choices, rounds, discarded flags, weights, membership and propensity scores on the saved exon candidate frame.")
    with a.out.open("x") as f:
        json.dump(result,f,indent=2);f.write("\n")
