"""Compare the SNPTEST Java CLI with the enumerated three-genotype R likelihood."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def hash_file(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def table(path, key):
    records={}
    with path.open(encoding="utf8",newline="") as handle:
        for row in csv.DictReader(handle,delimiter="\t"):
            if row[key] in records:
                raise ValueError(f"Duplicated {row[key]} in {path}")
            records[row[key]]=row
    return records



def check_null_rank(java, jar, root):
    # Identical dosage in all people, opposite-sign maxima, same disease risks.
    folder = root / "rank-control"
    folder.mkdir()
    sample = folder / "control.sample"
    gen = folder / "control.gen"
    lines = ["ID_1 ID_2 missing outcome", "0 0 0 B"]
    for i in range(200):
        cases_in_group = 20 if i < 100 else 35
        lines.append(f"P{i} P{i} 0 {int(i % 100 < cases_in_group)}")
    sample.write_text("\n".join(lines) + "\n")
    mixture = ["0 1 0"] * 100 + ["0.5 0 0.5"] * 100
    certain = [("1 0 0", "0 1 0", "0 0 1")[i % 3] for i in range(200)]
    certain[-1] = "0 0 0"
    # Both split records have the same rsID and genomic position.
    gen.write_text("1 split rs_control 100 A C " + " ".join(mixture) + "\n"
                   + "1 split rs_control 100 A T " + " ".join(certain) + "\n")
    output = folder / "fit"
    subprocess.run([java, "-jar", str(jar.resolve()), "snptest", "newml",
                    "--gen", str(gen), "--sample", str(sample), "--pheno", "outcome",
                    "--out", str(output)], check=True, capture_output=True, text=True)
    rows = table(output / "results.tsv", "allele_B")
    qc = table(output / "sample-qc.tsv", "allele_B")
    if set(rows) != {"C", "T"} or set(qc) != set(rows):
        raise ValueError("Lost allele identity in the split records")
    bad, good = rows["C"], rows["T"]
    if ("NONREGULAR" not in bad["status"] or bad["beta_add"] != "NA"
            or bad["p_add"] != "NA" or int(bad["n"]) != 200):
        raise ValueError("A nonregular genotype mixture yielded regular additive inference")
    if int(good["n"]) != 199 or not math.isfinite(float(good["p_add"])):
        raise ValueError("The identifiable split variant had no finite test")
    if int(qc["C"]["eligible_low_mass"]) != 0 or int(qc["T"]["eligible_low_mass"]) != 1:
        raise ValueError("Incorrect missing-data counts for the split alleles")
    if bad["status"] not in (output / "WARNINGS.md").read_text():
        raise ValueError("Missing user-visible warning for the nonregular model")
    return {"singular_status": bad["status"], "singular_beta": bad["beta_add"],
            "singular_p": bad["p_add"], "regular_p": float(good["p_add"]),
            "included_per_split_allele": {a: int(v["n"]) for a, v in rows.items()},
            "results_sha256": hash_file(output / "results.tsv"),
            "qc_sha256": hash_file(output / "sample-qc.tsv")}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--reference",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    root=args.out.resolve();root.mkdir()
    data=args.reference.resolve(strict=True)
    expected=table(data/"reference.tsv","id")
    if set(expected)!={"GP_A","GP_B","GP_A_FLIP","CERTAIN"}:
        raise ValueError("Unexpected control panel")
    configurations={"additive":["age,female,carrier"],"interaction":["age,female","--interaction","carrier"]}
    groups={"additive":["beta_add","se_add","loglik_null","loglik_additive","lrt_add","p_add"],
            "interaction":["beta_g_ref","se_g_ref","beta_gxe","se_gxe","cov_g_gxe","loglik_full",
                           "lrt_interaction","p_interaction","lrt_joint","p_joint"]}
    summary={}
    for mode,opts in configurations.items():
        output=root/mode
        cmd=[args.java,"-jar",str(args.jar.resolve()),"snptest","newml","--gen",str(data/"challenge.gen"),
             "--sample",str(data/"challenge.sample"),"--pheno","outcome","--covariates",*opts,"--out",str(output)]
        run=subprocess.run(cmd,cwd=root,capture_output=True,text=True)
        if run.returncode:
            raise RuntimeError(f"{mode} failed with {run.returncode}: {run.stdout[-500:]} {run.stderr[-700:]}")
        observed=table(output/"results.tsv","rsid")
        if set(observed)!=set(expected):
            raise ValueError("The variant set changed")
        error={field:0.0 for field in groups[mode]}
        results={}
        for id,row in observed.items():
            ref=expected[id]
            if any(int(row[k])!=int(ref[k]) for k in ("n","cases","controls")):
                raise ValueError(f"Sample mask differs for {id}")
            results[id]={}
            for field in groups[mode]:
                actual=float(row[field]);target=float(ref[field])
                if not math.isfinite(actual):
                    raise ValueError(f"Nonfinite {id}/{field}, status {row['status']}")
                difference=abs(actual-target)
                if field.startswith("p_"):
                    if target<=0 or actual<=0:
                        raise ValueError("Control requires finite nonzero p-values")
                    difference=abs(math.log(actual)-math.log(target))
                    tolerance=2e-5
                elif field.startswith(("loglik","lrt_")):
                    tolerance=2e-6
                else:
                    tolerance=4e-5
                if difference>tolerance:
                    raise ValueError(f"{id}/{field}: native {actual} vs R {target}; discrepancy {difference}")
                error[field]=max(error[field],difference)
                results[id][field]=actual
        summary[mode]={"comparisons":len(expected)*len(groups[mode]),"max_abs_error_by_field":error,
                       "p_error_metric":"absolute difference of natural log p-values","estimates":results,
                       "output_sha256":hash_file(output/"results.tsv")}
    report={"status":"PASS","package_sha256":hash_file(args.jar),"samples_generated":960,"complete_samples":955,
            "cases":399,"controls":556,"comparison":summary,
            "inputs":{f:hash_file(data/f) for f in ("challenge.gen","challenge.sample","reference.tsv")},
            "scripts":{n:hash_file(Path(__file__).with_name(n)) for n in ("probability_reference.R","probability_compare.py")},
            "equal_dosage_check":{k:{"reference_interaction":float(expected[k]["beta_gxe"]),
                                      "dosage_interaction":float(expected[k]["dosage_beta_gxe"])} for k in expected}}
    report["null_rank_regression"] = check_null_rank(args.java, args.jar, root)
    print(json.dumps(report,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
