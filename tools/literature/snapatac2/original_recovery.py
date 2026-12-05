"""Check final packaged user actions for missing runtime, malformed fragments and empty QC outputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def run(a):
    with a.jar.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=a.jar_sha256:
            raise ValueError("Unexpected JAR digest.")
    a.out.mkdir(parents=True,exist_ok=False)
    bad=a.out/"invalid.tsv"
    bad.write_text("chr1\t50\t1\tbarcode\t1\n")
    checked={}
    for name,edition,python,fragments,expected,marker in (
        ("missing-runtime","2.4.0",a.out/"missing-python",a.inputs/"fragments.tsv",3,"SKIP3"),
        ("invalid-fragment","2.4.0",a.python,bad,2,"FAIL2")):
        out=a.out/name
        proc=subprocess.run(["java","-XX:ActiveProcessorCount=1","-Xmx256m","-jar",str(a.jar),"snapatac2",
            "qc","--version",edition,"--python",str(python),"--fragments",str(fragments),
            "--chrom-sizes",str(a.inputs/"chrom.sizes"),"--annotation",str(a.inputs/"genes.gff3"),"--out",str(out)],
            capture_output=True,text=True)
        warnings=(out/"WARNINGS.md").read_text()
        if proc.returncode!=expected or marker not in warnings or marker not in proc.stderr or (out/"results").exists():
            raise AssertionError("Missing or inconsistent diagnostic: "+name)
        if not any(word in warnings.lower() for word in ("select","install","correct","supply","restore","set ")):
            raise AssertionError("User action missing: "+name)
        checked[name]=dict(exit_code=proc.returncode,visible_in_stderr=True,warning_file=True,
                           action_present=True,published_partial_results=False)
    for edition in ("1.99.99.3","2.4.0"):
        out=a.normal/(edition+"-empty")
        warnings=(out/"WARNINGS.md").read_text()
        status=json.loads((out/"results/run.json").read_text())["status"]
        if status!="unreportable" or "UNREPORTABLE ANALYSIS" not in warnings or "threshold" not in warnings.lower():
            raise AssertionError("Empty run lacks original diagnostics.")
        checked[edition+"-empty"]=dict(status=status,warning_file=True,retained_diagnostic_qc=True,
                                       original_action="Inspect fragment reference, annotation and thresholds.")
    a.receipt.write_text(json.dumps(dict(jar_sha256=a.jar_sha256,recovery=checked),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","python","inputs","normal","out","receipt"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--jar-sha256",required=True)
    run(p.parse_args())
