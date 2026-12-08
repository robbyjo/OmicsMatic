"""Compare direct RunLCV with the two packaged builds and audit the source publications."""
import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path


def scalar_table(path):
    with path.open(newline="") as stream:
        row, = csv.DictReader(stream, delimiter="\t")
    return {key: float(value) for key, value in row.items()}


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(root, jar, pilot):
    expected = {"ldl-cad", "hdl-cad", "tg-cad", "cad-ldl", "cad-hdl", "cad-tg",
                "ldl-cad-no-mhc", "ldl-cad-default", "ldl-cad-maf05", "ldl-cad-deposited"}
    assert {p.stem for p in (root/"original").glob("*.tsv")} == expected
    fields = "zscore p_gcp_zero gcp gcp_se rho rho_se p_gcp_plus1 p_gcp_minus1 h2_z1 h2_z2".split()
    files = ["result.tsv", "posterior.tsv", "jackknife.tsv"]
    profiles = {}
    for name in sorted(expected):
        final = root/"final"/name
        source = scalar_table(root/"original"/(name+".tsv"))
        native = scalar_table(final/"result.tsv")
        assert list(native) == list(source) == fields
        assert all(math.isfinite(x) for x in [*source.values(), *native.values()])
        errors = {k: abs(native[k]-source[k]) for k in fields}
        prob = [k for k in fields if k.startswith("p_")]
        assert all((native[k] == 0) == (source[k] == 0) for k in prob)
        log_errors = [abs(math.log10(native[k])-math.log10(source[k])) for k in prob if source[k] > 0]
        assert max(errors.values()) < 1e-7 and max(log_errors) < 1e-7, name
        for f in files:
            assert (final/f).read_bytes() == (root/"qualified"/name/f).read_bytes()
        snps = int(re.search(r"^retained_snps: (\d+)$", (final/"manifest.yaml").read_text(), re.M)[1])
        profiles[name] = dict(snps=snps,gcp=native["gcp"],rho=native["rho"],p_gcp_zero=native["p_gcp_zero"],
                              scalar_fields=len(native),max_absolute_error=max(errors.values()),max_log10_p_error=max(log_errors),
                              scientific_tables_identical=files)
    swaps = {}
    for lipid in ["ldl","hdl","tg"]:
        f = scalar_table(root/"final"/(lipid+"-cad")/"result.tsv")
        r = scalar_table(root/"final"/("cad-"+lipid)/"result.tsv")
        errs = [abs(f["gcp"]+r["gcp"]),abs(f["zscore"]+r["zscore"]),abs(f["h2_z1"]-r["h2_z2"]),abs(f["h2_z2"]-r["h2_z1"])]
        for label in ("p_gcp_zero","rho","rho_se"):
            errs.append(abs(f[label]-r[label]))
        for a,b in (("p_gcp_plus1","p_gcp_minus1"),("p_gcp_minus1","p_gcp_plus1")):
            errs.append(abs(math.log10(f[a])-math.log10(r[b])))
        swaps[lipid]=max(errs)
    assert max(swaps.values()) < 1e-7
    assert (root/"final/ldl-cad/result.tsv").read_bytes()==(root/"final/ldl-cad-no-mhc/result.tsv").read_bytes()
    hfiles=["aligned.tsv","decisions.tsv"]
    for fmt in ["raw","cause"]:
        for f in hfiles:
            products = [root/run/("harmonize-"+fmt+"-"+enc)/f for run,enc in
                        [("final","plain"),("final","quoted"),("qualified","plain")]]
            assert len({checksum(p) for p in products})==1
    failed=root/"qualified/harmonize-raw"
    assert json.loads((failed/"analysis-status.json").read_bytes())["exit_code"]==2
    manifest=(failed/"manifest.yaml").read_text()
    replay={}
    for key,name in [("ld","ld.tsv.gz"),("trait1","glg_ldl.tsv.gz"),("trait2","vanderHarst_cad.tsv.gz")]:
        replay[key]=checksum(root/"intake-quoted"/name)
        assert f"{key}_sha256: {replay[key]}" in manifest
    p=json.loads((root/"REVIEW-PUBLISHED.json").read_bytes())
    reconstructed={}
    for lipid,printed in p["independent_Table1_CAD"].items():
        v=profiles[lipid+"-cad"]
        reconstructed[lipid]=dict(gcp_matches_printed=round(v["gcp"],2)==printed["gcp"],
                                  p_matches_printed=math.isclose(float(format(v["p_gcp_zero"],".2g")),printed["p_gcp_zero"],rel_tol=1e-12))
    assert all(x["gcp_matches_printed"] and not x["p_matches_printed"] for x in reconstructed.values())
    dep=profiles["ldl-cad-deposited"]
    assert round(dep["gcp"],2)==0.87 and math.isclose(float(format(dep["p_gcp_zero"],".2g")),3.6e-57,rel_tol=1e-12)
    with (root/"prepared/deposited-comparison.tsv").open() as fh:
        row,=csv.DictReader(fh,delimiter="\t");overlap={k:int(v) for k,v in row.items()}
    assert overlap["source_only"]==9015 and overlap["shared"]==overlap["shared_cross_products_within_1e_10"]==1028011
    return dict(status="PASS",jar_sha256=jar,previous_jar_sha256=pilot,original_commit="39950a8b9c67d812a5f7ec8a1df6951942cb258e",
                profiles=profiles,total_summary_fields=100,identical_replayed_tables=30,trait_swap_errors=swaps,
                zenodo_vs_printed=reconstructed,independent_ldl_rds_printed_gcp_and_p_matched=True,
                released_ldl_overlap=overlap,prior_quoted_exit_code=2,prior_quoted_reproduced_input_sha256=replay,
                harmonization_scientific_tables=hfiles,allele_comparison="REVIEW-ALIGN.json")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("root",type=Path)
    parser.add_argument("--jar-sha256",required=True);parser.add_argument("--pilot-sha256",required=True)
    args=parser.parse_args()
    result=check(args.root,args.jar_sha256,args.pilot_sha256)
    (args.root/"REVIEW-COMPARISON.json").write_text(json.dumps(result,indent=2)+"\n")
