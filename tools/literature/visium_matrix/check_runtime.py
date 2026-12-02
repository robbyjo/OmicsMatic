"""Report whether an existing licensed Linux Space Ranger executable is available."""
import argparse
import json
import platform
import re
import shutil
import subprocess
import sys

DOWNLOAD="https://www.10xgenomics.com/support/software/space-ranger/downloads/eula"
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable",default="spaceranger")
    p.add_argument("--expected-version")
    a=p.parse_args()
    result={"platform":platform.system(),"executable":shutil.which(a.executable),"download":DOWNLOAD}
    try:
        if result["platform"]!="Linux":raise ValueError("The original runtime requires Linux.")
        if not result["executable"]:raise ValueError("Space Ranger was not found at the selected path or on PATH.")
        x=subprocess.run([result["executable"],"--version"],capture_output=True,text=True,timeout=30,check=True)
        m=re.search(r"\bspaceranger[-\s]+v?(\d+\.\d+\.\d+)\b",x.stdout+" "+x.stderr,re.I)
        if not m:raise ValueError("The executable did not report a recognizable Space Ranger edition.")
        result["edition"]=m[1]
        if a.expected_version and m[1]!=a.expected_version:raise ValueError("Installed release differs from the requested study edition.")
        result.update(status="runtime-present",action="Supply the matching inputs, run the vendor installation test and independently verify a count output before crediting original execution.")
        code=0
    except (ValueError,OSError,subprocess.SubprocessError) as exc:
        result.update(status="skipped-dependency-unavailable",issue=str(exc),action="An authorized user can obtain the required edition through the vendor download form, install it privately on supported Linux and rerun this check with --executable and --expected-version. Otherwise skip original count analysis. Existing classic RNA count outputs can be processed by visium-matrix.")
        code=3
        print("SPACE RANGER COUNT SKIPPED. "+result["issue"]+" "+result["action"],file=sys.stderr)
    print(json.dumps(result))
    return code

if __name__=="__main__":raise SystemExit(main())
