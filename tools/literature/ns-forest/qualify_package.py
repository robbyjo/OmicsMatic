"""Exercise the packaged public commands and confirm the embedded originals and local test report."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
RESOURCE = "org/jlinalg/nsforest/"
OPS = ("original", "select", "score", "study")


def qualified(java, jar, work, tests):
    work.mkdir(parents=True, exist_ok=False)
    def run(args, wanted, message=None):
        command = [java, "-jar", str(jar), "nsforest", *map(str,args), "--no-config", "--no-log"]
        p = subprocess.run(command, capture_output=True, text=True, encoding="utf-8", errors="replace")
        if p.returncode != wanted or (message and message not in p.stdout+p.stderr):
            raise RuntimeError(f"{args[0]}: {p.returncode}, expected {wanted}: {(p.stderr+p.stdout)[-1500:]}")
        return p.stdout+p.stderr

    help_text=run(["--help"],0)
    assert all(k in help_text for k in OPS)
    for op in OPS:
        run([op,"--help"],0,"--out")
    run(["unrecognized"],2,"FAIL2")
    expression=work/"cells with spaces.tsv"
    expression.write_text("cell_id\tcluster\tA\tB\n1\tX\t6\t2\n2\tX\t7\t2\n"
                          "3\tY\t0\t4\n4\tY\t0\t5\n",encoding="utf-8")
    panel=work/"panel.tsv"
    panel.write_text("cluster\tgene\nX\tA\nY\tB\n",encoding="utf-8")
    ranks=work/"ranks.tsv"
    ranks.write_text("cluster\trank\tgene\timportance\nX\t1\tA\t1.0\nY\t1\tB\t1.0\n",encoding="utf-8")
    for op,flag,source in (("score","--panels",panel),("select","--ranks",ranks)):
        run([op,"--expression",expression,flag,source,"--out",work/op],0)
        with (work/op/"results.tsv").open(encoding="utf-8",newline="") as f:
            results=list(csv.DictReader(f,delimiter="\t"))
        assert len(results)==2 and {r["clusterName"] for r in results}=={"X","Y"}
        assert all(float(r["f_score"])==1 and [int(r[k]) for k in ("TN","FP","FN","TP")]==[2,0,0,2] for r in results)
    run(["score","--expression",work/"missing.tsv","--panels",panel,"--out",work/"skipped"],3)
    panel.write_text("cluster\tgene\nX\tunknown\n",encoding="utf-8")
    run(["score","--expression",expression,"--panels",panel,"--out",work/"invalid"],2)
    tests_run={}
    for f in sorted(tests.glob("TEST-org.jlinalg.cli.NSForest*Test.xml")):
        suite=ElementTree.parse(f).getroot()
        metrics={k:int(suite.get(k)) for k in ("tests","failures","errors","skipped")}
        assert metrics["tests"]>0 and not any(metrics[k] for k in ("failures","errors","skipped"))
        tests_run[suite.get("name")]=metrics
    assert {"org.jlinalg.cli.NSForestNativeTest","org.jlinalg.cli.NSForestStudyTest"} <= set(tests_run)
    with ZipFile(jar) as z:
        assets={}
        for p in sorted((ROOT / "src/main/resources" / RESOURCE).iterdir()):
            if p.is_file():
                data=p.read_bytes()
                assert z.read(RESOURCE+p.name)==data
                assets[RESOURCE+p.name]=hashlib.sha256(data).hexdigest()
    return dict(status="PASS",jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),help=list(OPS),
                packaged_resources=assets,tests=tests_run,known_panels=2,selected_panels=2,
                expected_exits={"unknown_operation":2,"missing_expression":3,"missing_gene_in_present_expression":2})


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--java",default="java")
    for k in ("jar","work","test-results","report"):
        ap.add_argument("--"+k,type=Path,required=True)
    opts=ap.parse_args()
    result=qualified(opts.java,opts.jar,opts.work,opts.test_results)
    with opts.report.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
