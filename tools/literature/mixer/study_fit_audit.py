"""Audit original MiXeR study jobs and compare every reported architecture estimate with the packaged Java command."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

TRAITS = ("ADHD","AN")
MODELS = [("ADHD","fit1"),("AN","fit1"),("ADHD_AN","fit2"),("ADHD","test1"),("AN","test1"),("ADHD_AN","test2")]


def read(path):
    return json.loads(path.read_bytes())


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def nonfinite_count(value):
    if isinstance(value, dict):
        return sum(nonfinite_count(v) for v in value.values())
    if isinstance(value, list):
        return sum(nonfinite_count(v) for v in value)
    return int(isinstance(value, float) and not math.isfinite(value))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","gwases","fits","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    source = [read(args.gwases/(trait+"-qc")/"receipt.json") for trait in TRAITS]
    for trait,rec in zip(TRAITS,source):
        if rec["output_sha256"] != sha(args.gwases/(trait+"-qc")/"trait.sumstats"):
            raise ValueError("Study input digest differs for "+trait)
    (args.out/"gwas.json").write_text(json.dumps(dict(source_rows=sum(r["counts"]["all_source_rows"] for r in source),
        paper_filters="Per-SNP effective N > 50% of total effective N, INFO > 0.6, unambiguous biallelic SNPs, MAF > 1% when available. This study slice is outside the MHC. Only rs identifiers enter the released reference.",
        records=source),indent=2)+"\n")
    stats=[]
    arch=[]
    for rep in (1,2):
        for label,stage in MODELS:
            pref = args.fits/f"rep{rep}"/(label+"."+stage)
            data = read(Path(str(pref)+".json"))
            run = read(Path(str(pref)+".receipt"))
            if run["exit"]!=0 or data["options"]["analysis"] != stage:
                raise ValueError("Missing or wrong original stage for "+str(pref))
            workspace = args.out/f"rep{rep}-{label}-{stage}"
            subprocess.run(["java","-jar",str(args.jar),"mixer","architecture","--input",str(pref)+".json","--out",str(workspace)],check=True)
            with (workspace/"architecture.tsv").open() as stream:
                native={r["parameter"]:float(r["point_estimate"]) for r in csv.DictReader(stream,delimiter="\t")}
            expected = {k:v["point_estimate"] for k,v in data["ci"].items()}
            if expected.keys()-native.keys():
                raise ValueError(("Original parameters missing from Java output",expected.keys()-native.keys()))
            extra_native_keys=sorted(native.keys()-expected.keys())
            residuals={k:abs(float(v)-native[k]) for k,v in expected.items()}
            for k,v in expected.items():
                if not math.isclose(v, native[k], abs_tol=1e-12, rel_tol=1e-12):
                    raise ValueError((pref,k,v,native[k]))
            if extra_native_keys:
                if extra_native_keys != ["fraction_concordant_within_shared"]:
                    raise ValueError(extra_native_keys)
                # This is added by the original replicate combiner, not by per-fit ci.
                rho=data["params"]["rho_beta"]
                if not math.isclose(native[extra_native_keys[0]],.5+math.asin(rho)/math.pi,abs_tol=1e-14):
                    raise ValueError("Incorrect concordance.")
            arch.append(dict(replicate=rep,trait=label,stage=stage,source_json_sha256=sha(Path(str(pref)+".json")),
                             source_parameters=len(expected),exact_parameters=sum(v==0 for v in residuals.values()),
                             max_abs_delta=max(residuals.values()),extra_native_fields=extra_native_keys))
            warnings=[]
            for entry in ("optimize","inft_optimize"):
                for step,res in data.get(entry,[]):
                    if "success" in res and not res["success"]:
                        warnings.append(entry+"/"+step+": "+str(res.get("message","optimizer did not converge")))
            keys=("h2","nc@p9","sig2_beta","h2_T1","h2_T2","nc1@p9","nc2@p9","nc12@p9","dice","rg","rho_beta")
            row=dict(replicate=rep,trait=label,stage=stage,chromosome=21,num_reference_snps=int(data["options"]["num_snp"]),
                 num_tag=int(data["options"]["num_tag"]),sum_weights=data["options"]["sum_weights"],
                 optimized_stages=",".join(step for step,_ in data["optimize"]),optimizer_warnings=" | ".join(warnings))
            row.update({k:expected.get(k,"") for k in keys})
            row["fraction_concordant_within_shared"]=native.get("fraction_concordant_within_shared","")
            row["fit_aic_vs_min_overlap"] = ""
            row["fit_aic_vs_max_overlap"] = ""
            if stage == "fit2":
                steps = dict(data["optimize"])
                grid = steps["brute1"]["Jout"]
                best = data["optimize"][-1][1]["fun"]
                row["fit_aic_vs_min_overlap"] = 2*(grid[0]-best)-2
                row["fit_aic_vs_max_overlap"] = 2*(grid[-1]-best)-2
            diagnostics = {k:nonfinite_count(data[k]) for k in ("power","qqplot","qqplot_bins","pdf","pdf_zgrid")
                           if k in data}
            row["diagnostic_nonfinite_by_section"] = json.dumps(diagnostics,sort_keys=True)
            stats.append(row)
    with (args.out/"fits.tsv").open("x",newline="",encoding="utf-8") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(stats[0]),delimiter="\t",lineterminator="\n");writer.writeheader();writer.writerows(stats)
    receipt=dict(status="PASS",jar_sha256=sha(args.jar),stages=len(arch),source_point_estimates=sum(x["source_parameters"] for x in arch),
                 numerically_exact=sum(x["exact_parameters"] for x in arch),max_abs_delta=max(x["max_abs_delta"] for x in arch),
                 rows=arch,output_sha256=sha(args.out/"fits.tsv"))
    (args.out/"architecture.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
