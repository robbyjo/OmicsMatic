"""Compare packaged native STAAR statistics to direct version 0.9.6 results on measured human data."""
import argparse
import csv
import hashlib
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess


def read(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(jar, oracle, output, case):
    name = case["case"]
    source, run = oracle / name, output / name
    output.mkdir(parents=True, exist_ok=True)
    command = ["java", "-Xmx192m", "-jar", str(jar), "staar", "score-test",
               "--scores", str(source / "scores.tsv"), "--covariance", str(source / "covariance.tsv"),
               "--gene", case["gene"], "--mask", case["mask"], "--rare-maf", case["cutoff"],
               "--model", case["model"], "--out", str(run)]
    if case["model"] == "gaussian":
        command.extend(["--residual-df", case["df"]])
    with (output / (name + ".log")).open("x") as log:
        subprocess.run(command, stdout=log, stderr=log, check=True)
    original = read(source / "expected-components.tsv")
    java = read(run / "components.tsv")
    values = []
    tests, betas = ["SKAT", "Burden", "ACAT-V"], ["1,25", "1,1"]
    assert len(original) == len(java)
    n = int(case["annotations"])
    for x, y in zip(original, java):
        block = int(x["block"]) - 1
        index = int(x["index"]) - 1
        role = "baseline" if index == 0 else "combined" if index == n + 1 else "annotation"
        assert (y["gene"], y["mask"], y["test"], y["beta_weight"], y["role"]) == (
            case["gene"], case["mask"], tests[block // 2], betas[block % 2], role)
        if role == "annotation":
            assert y["annotation"] == "centrality"
        values.append((float(x["p"]), float(y["pvalue"])))
    a, b = read(source / "expected-omnibus.tsv")[0], read(run / "omnibus.tsv")[0]
    values.extend((float(a[k]), float(b[k])) for k in ("STAAR_O", "ACAT_O"))
    expected_flags = read(source / "expected-eligibility.tsv")
    got_flags = read(run / "eligibility.tsv")
    assert [(r["variant_id"], r["eligible"].lower()) for r in expected_flags] == [
        (r["variant_id"], r["eligible"]) for r in got_flags]
    assert sum(r["eligible"] == "true" for r in got_flags) == int(case["eligible"])
    disagreement = sum(not math.isclose(x, y, rel_tol=1e-7, abs_tol=1e-13) for x, y in values)
    second = output / (name + "-combined")
    with (output / (name + "-combined.log")).open("x") as log:
        subprocess.run(["java", "-Xmx192m", "-jar", str(jar), "staar", "combine-components",
                        "--components", str(run / "components.tsv"), "--out", str(second)],
                       stdout=log, stderr=log, check=True)
    assert (second / "omnibus.tsv").read_bytes() == (run / "omnibus.tsv").read_bytes()
    return dict(case=name,model=case["model"],mask=case["mask"],cutoff=float(case["cutoff"]),
                eligible=int(case["eligible"]),common_mac_above_ten=int(case["mac_gt10"]),
                variants_checked=len(got_flags),pvalues_checked=len(values),disagreements=disagreement,
                max_absolute_difference=max(abs(x-y) for x,y in values),
                max_relative_difference=max(abs(x-y)/max(1e-300,abs(x)) for x,y in values),
                roundtrip_byte_identical=True)


def boundary_check(jar, oracle, output):
    run=output/"near-mean"
    subprocess.run(["java","-Xmx192m","-jar",str(jar),"staar","score-test","--scores",str(oracle/"scores.tsv"),
                    "--covariance",str(oracle/"covariance.tsv"),"--model","mixed","--out",str(run)],check=True)
    direct=read(oracle/"expected.tsv")
    computed=[r for r in read(run/"components.tsv") if r["role"]=="baseline"]
    assert len(direct)==len(computed)==6
    errors=[]
    for a,b in zip(direct,computed):
        assert (a["test"],a["beta_weight"])==(b["test"],b["beta_weight"])
        errors.append(abs(float(a["p"])-float(b["pvalue"])))
    errors.append(abs(float(read(oracle/"expected-omnibus.tsv")[0]["p"])-float(read(run/"omnibus.tsv")[0]["STAAR_O"])))
    assert max(errors)<1e-12
    return dict(source_saddle_sentinel=2,mac_boundary=[10,11],source_cct_endpoints_checked=3,
                numerical_checks=len(errors),max_absolute_difference=max(errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","oracle","boundary","out","receipt"):
        parser.add_argument("--"+key,type=Path,required=True)
    args = parser.parse_args()
    cases = read(args.oracle / "cases.tsv")
    assert cases and len({r["case"] for r in cases}) == len(cases)
    assert {r["model"] for r in cases} == {"gaussian","binomial","mixed"}
    with ThreadPoolExecutor(max_workers=3) as pool:
        checks = list(pool.map(lambda r: compare(args.jar,args.oracle,args.out,r),cases))
    with args.jar.open("rb") as binary:
        digest=hashlib.file_digest(binary,"sha256").hexdigest()
    receipt=dict(status="PASS" if not sum(r["disagreements"] for r in checks) else "FAIL",
                 jar_sha256=digest,reference="STAAR 0.9.6 (2f67fafec591a45e81a54eca24564b09ce90e252)",
                 source="Measured public GEUVADIS CEU gene expression/detection and matched chr19 genotypes",
                 samples=91,model_notes="Mixed uses the direct original dense SMMAT known-covariance projection. It does not estimate donor kinship.",
                 cases=len(checks),pvalues_checked=sum(r["pvalues_checked"] for r in checks),
                 eligibility_checks=sum(r["variants_checked"] for r in checks),
                 disagreements=sum(r["disagreements"] for r in checks),
                 max_absolute_difference=max(r["max_absolute_difference"] for r in checks),
                 max_relative_difference=max(r["max_relative_difference"] for r in checks),comparisons=checks)
    receipt["boundary_verification"]=boundary_check(args.jar,args.boundary,args.out)
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n")
    print(receipt["status"], receipt["cases"], receipt["pvalues_checked"], receipt["disagreements"])
    if receipt["status"]!="PASS":
        raise SystemExit(1)


if __name__=="__main__":
    main()
