"""Read every private test result and publish technical discrepancies and sample counts only."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def read(path):
    return json.loads(path.read_text())


def compare(prepared,direct,packaged,native,jar,country_log,country_prepared):
    baseline=read(direct/"results.json")
    engines={"original":read(packaged/"results.json"),"native":read(native/"results.json")}
    if any(set(v)!=set(baseline) for v in engines.values()):
        raise ValueError("A comparison mode is missing")
    cases=read(prepared/"cases.json")
    rows=[]
    maxima={name:{field:0.0 for field in ("p_value","statistic","beta","variance")} for name in engines}
    checked={name:{field:0 for field in maxima[name]} for name in engines}
    for test,src in baseline.items():
        dataset,kernel,conditioning=test.rsplit("-",2)
        case=cases[dataset]
        recorded={}
        for name,results in engines.items():
            row=results[test]
            if (row["status"]!="reported" or row["trait"]!=case["trait"] or row["kernel"]!=kernel
                    or row["conditioning"]!=conditioning or int(row["n_samples"])!=case["samples"]
                    or int(row["n_features"])!=case["features"] or int(row["n_condition"])!=int(conditioning!="none")):
                raise ValueError("Incorrect result axes or status: "+test)
            result={"status":row["status"],"method":row["method"],"absolute_differences":{}}
            for field in checked[name]:
                ref=src[field]
                if ref is None:
                    if row[field] not in ("","NA","NaN","nan"):
                        raise ValueError("Unexpected emitted coefficient or variance")
                    continue
                value=float(row[field]);diff=abs(ref-value)
                atol=2e-8 if field=="statistic" else 5e-11
                if not math.isclose(ref,value,rel_tol=2e-10,abs_tol=atol):
                    raise ValueError(f"{test}: {name} {field} exceeds original comparison tolerance")
                result["absolute_differences"][field]=diff
                maxima[name][field]=max(maxima[name][field],diff)
                checked[name][field]+=1
            recorded[name]=result
        rows.append({"dataset":dataset,"trait":case["trait"],"mode":kernel,"conditioning":conditioning,
                     "n_samples":case["samples"],"n_features":case["features"],
                     "source_status":"reported","engines":recorded})
    if len(rows)!=20:
        raise ValueError("Expected 18 quantitative and two logistic comparisons")
    import csv
    with (country_prepared/"asthma/samples.tsv").open() as src:
        people=list(csv.DictReader(src,delimiter="\t"))
    country_design=[c for c in people[0] if c.startswith("country_")]
    strata={name:[r for r in people if r[name]=="1"] for name in country_design}
    strata["reference"]=[r for r in people if all(r[n]=="0" for n in country_design)]
    one_class=sum(len({r["phenotype"] for r in group})==1 for group in strata.values())
    with jar.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    warning=country_log.read_text().count("Maximum Likelihood optimization failed to converge")
    if not warning or not one_class:
        raise ValueError("Expected original source country-design warning was not recovered")
    return {"qualified_jar_sha256":digest,"source_version":"0.4.3","source_commit":"2d49c3977b22ed26587c864967726ab3bb6ba70e",
            "scope":"Independent observed human score-test comparison. The 91 CEU GEUVADIS donors form one cohort tested at three loci. P154 participant data were not rerun.",
            "cases":rows,"comparisons":checked,"maximum_absolute_difference":maxima,
            "asthma_source_subjects":cases["asthma"]["available"],"asthma_complete_cases":cases["asthma"]["cases"],
            "asthma_complete_controls":cases["asthma"]["controls"],"asthma_evaluable_design":cases["asthma"]["covariates"],
            "asthma_country_diagnostic":{"single_outcome_country_strata":one_class,"source_warning_count":warning,
            "warning":"Adding all country indicators produced a nonconvergent original logistic null fit. Withhold inference from that design."},
            "tolerances":{"relative":2e-10,"absolute_statistic":2e-8,"absolute_p_beta_variance":5e-11},
            "interpretation":"The numerical comparisons validate these inputs and tests. They do not estimate clinical risk or establish association significance in another population."}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("prepared","direct","packaged","native","jar","country_log","country_prepared","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    result=compare(a.prepared,a.direct,a.packaged,a.native,a.jar,a.country_log,a.country_prepared)
    a.output.write_text(json.dumps(result,indent=2)+"\n")
