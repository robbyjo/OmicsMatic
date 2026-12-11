"""Compare every packaged regional result with the authors' deposited figure data and independent oracles."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def table(path):
    with path.open("rt", encoding="utf8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def verify(results, expected_regions, expected_locations, study, stats):
    source = json.loads(study.read_bytes())
    reference_stats = json.loads(stats.read_bytes())
    assert digest(expected_regions) == source["region_oracle"]["sha256"]
    assert digest(expected_locations) == source["location_oracle"]["sha256"]
    actual = table(results/"events.tsv")
    by_id = {r["prediction_id"]:r for r in actual}
    assert len(actual) == len(by_id)
    region_rows = table(expected_regions)
    assert {r["prediction_id"] for r in actual if r["both_in_window"]=="true"} == {r["prediction_id"] for r in region_rows}
    for expected in region_rows:
        r = by_id[expected["prediction_id"]]
        for out, original in (("population","condition"),("chromosome","chromosome"),("position_1","position_1"),("position_2","position_2"),
                              ("type","type"),("span_bp","span"),("overlap_bp","overlap_bases")):
            assert r[out] == expected[original], (r["prediction_id"], out)
        for field in ("either_endpoint","full_span"):
            assert r[field] == ("true" if expected[field]=="1" else "false")
        if int(expected["span"]):
            assert math.isclose(float(r["overlap_fraction"]),int(expected["overlap_bases"])/int(expected["span"]),rel_tol=1e-12)
        else:
            assert r["overlap_fraction"]=="NA"
    locations = table(expected_locations)
    assert {r["prediction_id"] for r in actual if r["location_panel"]=="true"} == {r["prediction_id"] for r in locations}
    for expected in locations:
        r = by_id[expected["prediction_id"]]
        assert [r[k] for k in ("population","position_1","position_2","type")]==[expected[k] for k in ("condition","position_1","position_2","type")]
    counts = table(results/"counts.tsv")
    assert {r["population"] for r in counts}==set(source["by_condition"])
    fields = {"deletions":"deletions","deletions_gt_10000":"deletions_gt10000","duplications_lt_5000":"duplications_lt5000",
              "duplications_either_endpoint":"duplications_lt5000_either_endpoint","duplications_full_span":"duplications_lt5000_full_span",
              "location_deletions":"location_deletion","location_small_duplications":"location_duplication"}
    for r in counts:
        expected = source["by_condition"][r["population"]]
        assert all(int(r[output])==expected[name] for output,name in fields.items())
        expected = reference_stats["summaries"][r["population"]]
        assert int(r["finite_deletion_overlaps"])==expected["n"] and math.isclose(float(r["median_deletion_overlap"]),expected["median"],abs_tol=1e-14)
    whole=table(results/"amplicon-counts.tsv")
    lookup={(row["population"],row["chromosome"],row["type"]):int(row["predictions"]) for row in whole}
    panels=source["grouped_count_panels"]
    for n,condition in enumerate(source["conditions"]):
        for kind,counts_by_group in panels["figure5b"]["counts"].items():
            assert sum(v for (group,chrom,typ),v in lookup.items() if group==condition and typ==kind)==counts_by_group[n]
        for kind in ("deletion","duplication"):
            for chrom,values in panels["ED10a_"+kind]["counts"].items():assert lookup[(condition,chrom,kind)]==values[n]
    tests = table(results/"deletion-tests.tsv")
    assert {r["population"] for r in tests}==set(reference_stats["tests"])
    for r in tests:
        e = reference_stats["tests"][r["population"]]
        assert r["baseline"]=="T0" and int(r["n_baseline"])==e["n_baseline"] and int(r["n_population"])==e["n_comparison"]
        assert float(r["u_baseline"])==e["u_baseline"] and math.isclose(float(r["two_sided_p"]),e["two_sided_p"],rel_tol=1e-12)
    return dict(status="PASS",region_rows=len(region_rows),location_rows=len(locations),
                whole_amplicon_figure_counts_compared=36,original_region_sha256=digest(expected_regions),original_location_sha256=digest(expected_locations),
                study_sha256=digest(study),stats_sha256=digest(stats),counts=counts,rank_tests=tests,
                generated_sha256={name:digest(results/name) for name in ("events.tsv","counts.tsv","amplicon-counts.tsv","deletion-tests.tsv")})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("results","expected-regions","expected-locations","study","stats"):
        p.add_argument("--"+name,required=True,type=Path)
    args=p.parse_args()
    print(json.dumps(verify(args.results,args.expected_regions,args.expected_locations,args.study,args.stats),indent=2))
