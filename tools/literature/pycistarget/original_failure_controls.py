"""Check final-JAR diagnostic status, user action, and incomplete-output handling."""
import argparse
import json
import subprocess
from pathlib import Path

if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--python",type=Path,required=True)
    p.add_argument("--fixture",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    o=p.parse_args()
    o.out.mkdir(parents=True,exist_ok=False)
    damaged=o.out/"invalid-interval.tsv"
    damaged.write_text("set\tchrom\tstart\tend\na\tchr1\t10\t10\nb\tchr1\t20\t21\n")
    mixed=o.out/"mixed.tsv"
    mixed.write_text("collection\tset\tchrom\tstart\tend\nx\ta\tchr1\t0\t5\ny\tb\tchr1\t10\t20\n")
    prep=o.fixture
    cases=[
        ("python-unavailable",3,"--python",o.out/"unavailable-python","Supply --python"),
        ("database-unavailable",3,"--database",o.out/"missing.feather","missing local input"),
        ("invalid-interval",2,"--sets",damaged,"positive-width"),
        ("ambiguous-background",2,"--sets",mixed,"Select one --collection"),
        ("missing-transcript-starts",2,"--region-mode","without-promoters","Supply --tss"),
    ]
    report=[]
    for name,expected,key,val,action in cases:
        result=o.out/name
        args={"--method":"dem","--python":o.python,"--sets":prep/"sets.tsv","--annotations":prep/"annotations.tbl",
              "--database":prep/"control.regions_vs_motifs.scores.feather","--out":result}
        args[key]=val
        cmd=["java","-jar",str(o.jar),"pycistarget","original"]+[str(i) for pair in args.items() for i in pair]+["--no-config","--no-log"]
        r=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        notice=(result/"WARNINGS.md").read_text()
        status=(result/"status.tsv").read_text()
        assert r.returncode==expected and action in r.stderr and action in notice and status.rstrip().endswith(str(expected)),name
        assert not (result/"enrichment.tsv").exists(),name
        report.append(dict(case=name,actual_exit=expected,action_visible_in_stderr_and_warning=True))
    (o.out/"report.json").write_text(json.dumps(report,indent=2)+"\n")
