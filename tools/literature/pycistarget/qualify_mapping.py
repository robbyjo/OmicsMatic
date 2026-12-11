"""Run and compare complete mappings for the two reconstructed P008 tissue cohorts."""
import argparse
import json
import hashlib
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","python","database","epithelium","mesenchyme","out"):
        ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--java",default="java")
    args=ap.parse_args()
    directory=args.out.resolve()
    directory.mkdir(exist_ok=False,parents=True)
    verifier=Path(__file__).resolve().with_name("compare_mapping.py")
    report={"jar_sha256":digest(args.jar),"comparison_source_sha256":digest(verifier),
            "overlap_fraction":0.4,"tissues":{}}
    for tissue in ("epithelium","mesenchyme"):
        data=getattr(args,tissue).resolve()
        out=directory/tissue
        with (directory/(tissue+".log")).open("x") as log:
            subprocess.run([args.java,"-Xmx1800m","-XX:ActiveProcessorCount=2","-jar",str(args.jar),
                            "pycistarget","map","--regions",str(data),"--database",str(args.database),
                            "--out",str(out),"--no-log","--no-config"],stdout=log,stderr=log,check=True)
            result=directory/(tissue+"-comparison.json")
            subprocess.run([str(args.python),str(verifier),"--regions",str(data),"--database",str(args.database),
                            "--result",str(out),"--out",str(result)],stdout=log,stderr=log,check=True)
        report["tissues"][tissue]=json.loads(result.read_bytes())
    report["status"]="PASS"
    report["scope"]="All memberships in reconstructed topic sets from one public human donor. Set labels and unmapped input rows were preserved."
    with (directory/"MAP-VALIDATION.json").open("x",encoding="utf8") as dst:
        json.dump(report,dst,indent=2)
        dst.write("\n")
