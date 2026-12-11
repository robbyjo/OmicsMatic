"""Qualify the packaged P120 study operation with and without an independent comparison table."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import json
import subprocess
from pathlib import Path
from verify_p120_study import sha, verify


def main(a):
    a.out.mkdir()
    receipts = []
    for name, source in (("without-comparison", None), ("with-comparison", a.comparison)):
        dest = a.out / name
        cmd = [str(a.java), "-Xmx1g", "-jar", str(a.jar), "mendelvar", "study",
               "--workbook", str(a.workbook), "--out", str(dest)]
        if source is not None:
            cmd.extend(("--compare", str(source)))
        cmd.extend(("--no-config", "--no-log"))
        with (a.out / (name+".log")).open("x",encoding="utf8") as log:
            run = subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
        if run.returncode:
            warn=dest/"WARNINGS.md"
            reason=warn.read_text(encoding="utf8") if warn.exists() else (a.out/(name+".log")).read_text(encoding="utf8")
            raise RuntimeError("Packaged "+name+" failed: "+reason)
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"]==0
        receipts.append(verify(a.workbook,dest,a.jar,source))
    plain,compared=receipts
    assert "comparison.tsv" not in plain["file_hashes"]
    assert all(compared["file_hashes"][k]==v for k,v in plain["file_hashes"].items())
    compared["runs_checked"]=["without optional comparison","with optional comparison"]
    compared["baseline_matches_all_common_output_tables"]=True
    compared["qualification_driver_sha256"]=sha(Path(__file__))
    compared["comparison_scope"]="Published ST17 Mendelian flags versus disease_overlap.txt supplied to this run. Interpret the reference source, coverage and filtering separately."
    with (a.out/"STUDY-VALIDATION.json").open("x",encoding="utf8") as f:
        json.dump(compared,f,indent=2)
        f.write("\n")
    print(json.dumps(compared["comparison"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("java","jar","workbook","comparison","out"):
        p.add_argument(name,type=Path)
    main(p.parse_args())
