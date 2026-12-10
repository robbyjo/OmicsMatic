"""Compare a preceding executable's complete study evidence to the final release."""
import argparse
import hashlib
import json
from pathlib import Path


def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("candidate-native","candidate-package","final-native","final-package","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    report={"status":"PASS","comparison":"Historical preceding candidate and final package on identical direct measured inputs",
            "driver_sha256":digest(Path(__file__))}
    for kind,first,last in (("native",a.candidate_native,a.final_native),("original",a.candidate_package,a.final_package)):
        x=json.loads(first.read_text());y=json.loads(last.read_text())
        if x["status"]!="PASS" or y["status"]!="PASS":raise ValueError(f"{kind} has an unverified report")
        if x["jar_sha256"]==y["jar_sha256"]:raise ValueError("Expected two distinct package hashes")
        omit={"jar_sha256","driver_sha256"}
        clean=lambda d:{k:v for k,v in d.items() if k not in omit}
        if clean(x)!=clean(y):raise ValueError(f"Scientific or completion-state difference in {kind} releases")
        report[kind]={"candidate_jar_sha256":x["jar_sha256"],"final_jar_sha256":y["jar_sha256"],
            "candidate_report_sha256":digest(first),"final_report_sha256":digest(last),
            "identical_scientific_and_failure_records":True,"tested_rows":y["tested"],
            "significant_rows":y["significant"],"merged_rows":y["merged"],
            "compared_cases":len(y["cases"])}
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
