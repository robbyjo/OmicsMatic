"""Compare all fitted source statistics and source-threshold interpretations on complete chromosome panels."""
import argparse
import csv
import json
import math
from pathlib import Path

TRAITS=["GORD","GSD","IBS","PUD","GI-loading-weighted","GI-equal-weighted"]


def result(path):
    with path.open() as f: row,=list(csv.DictReader(f,delimiter="\t"))
    return {k:float(v) for k,v in row.items()}


def run(stage,jar_hash):
    analysis=stage/"analysis"; pkg=analysis/"packaged"; profiles={}
    for trait in TRAITS:
        d=result(analysis/"direct"/(trait+".tsv")); native=result(pkg/("fit-"+trait)/"result.tsv"); orig=result(pkg/("original-"+trait)/"result.tsv")
        assert set(d)==set(native)==set(orig) and all(math.isfinite(x) for x in d.values())
        diffs={source:{k:abs(d[k]-row[k]) for k in row} for source,row in [("original",orig),("native",native)]}
        for source in diffs:
            assert max(v/max(1,abs(d[k])) for k,v in diffs[source].items())<2e-7
        info=json.loads((analysis/"pairs"/(trait+".json")).read_bytes())
        profiles[trait]=dict(variants=info["input_rows"],source=d,native_abs_difference=diffs["native"],original_abs_difference=diffs["original"],
            nominal_p_below_0_05=d["p_gcp_zero"]<.05,passes_p131_rule=d["p_gcp_zero"]<.05 and abs(d["gcp"])>.6,
            meets_both_source_h2_z_gt_7=d["h2_z1"]>7 and d["h2_z2"]>7,
            source_warnings=(pkg/("original-"+trait)/"WARNINGS.md").read_text() if (pkg/("original-"+trait)/"WARNINGS.md").is_file() else "")
        if trait in TRAITS[:4]:profiles[trait]["packaged_allele_alignment"]=json.loads((pkg/("harmonization-"+trait+".json")).read_bytes())
        else:profiles[trait]["composite_design"]=info
    out=dict(status="PASS",jar_sha256=jar_hash,source_commit="39950a8b9c67d812a5f7ec8a1df6951942cb258e",blocks=100,
             n_profiles=len(profiles),n_reported_values=sum(len(x["source"]) for x in profiles.values()),profiles=profiles,
             limits="Comparisons use PGC 2025 EUR depression without 23andMe in place of the Als et al. source. Four component traits and two sensitivity composites do not recover the missing GenomicSEM first-order factor. Exact historical LCV version, LD source version and input variant list were not supplied.")
    (stage/"STUDY-PACKAGE.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar_sha");a=p.parse_args();run(a.stage,a.jar_sha)
