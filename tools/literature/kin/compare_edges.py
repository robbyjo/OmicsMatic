"""Compare all upstream/native report fields across the five synthetic report edge cases and six original hash seeds."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from itertools import combinations

from compare import REPORTS, read, write
from summary_edges import create

FLAGS = {"tie":{"tied-outside-degree-runner-up"}, "no-ibd1":{"no-IBD1-windows"},
         "unsupported":{"source-minus-nine-sentinel","no-finite-model-likelihood","tied-best-model","no-IBD1-windows"}}


def equal(first,second):
    if first==second:
        return True
    try:
        return math.isclose(float(first),float(second),rel_tol=1e-13,abs_tol=1e-12)
    except ValueError:
        return False


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("packaged",type=Path)
    args=cli.parse_args()
    t=args.packaged.resolve()
    jar=json.loads((t/"runs.json").read_text())["jar_sha256"]
    evidence={}
    with tempfile.TemporaryDirectory() as temp:
        for case,winners in {"first-only":["pc"], "mixed":["pc","un","gr"], "no-ibd1":["sib"], "tie":["pc"], "unsupported":["un"]}.items():
            root=Path(temp)/case
            pairs=create(root,winners,case)
            native=t/("edge-"+case)
            seeds=(0,1,2,3,4,5) if case in ("unsupported","tie") else (0,)
            snapshots=[]
            for seed in seeds:
                env=dict(os.environ,PYTHONHASHSEED=str(seed),OPENBLAS_NUM_THREADS="1")
                cmd="from KIN.hmm_scripts.helpers import hmm_results; from KIN.hmm_scripts.constants import RELS; import sys; hmm_results(sys.argv[1]+'/',sys.argv[2:],RELS)"
                subprocess.run([sys.executable,"-c",cmd,str(root),*pairs],env=env,check=True,stdout=subprocess.DEVNULL)
                snapshots.append({f:read(root/f) for f in REPORTS})
            totals=0
            for report in REPORTS:
                target=read(native/report)
                baseline=snapshots[0][report]
                if baseline[0]!=target[0] or len(target)!=len(pairs)+1:
                    raise ValueError("Header or row count mismatch: "+case+"/"+report)
                for rownum,targetrow in enumerate(target[1:],1):
                    for column,(field,cell) in enumerate(zip(target[0],targetrow)):
                        original=[s[report][rownum][column] for s in snapshots]
                        if not any(equal(cell,o) for o in original):
                            raise ValueError("Original never produced %r, case %s report %s pair %s column %s possible %s" %
                                (cell,case,report,targetrow[1],field,original))
                        if len(set(original))!=1 and field not in ("Second Guess","second_guess"):
                            raise ValueError("Unexpected source nondeterminism: "+field)
                        totals+=1
            with (native/"pair-diagnostics.tsv").open() as diags:
                encountered={r[1] for r in list(csv.reader(diags,delimiter="\t"))[1:]}
            required=FLAGS.get(case,set())
            if not required.issubset(encountered) or (required and not (native/"WARNINGS.md").is_file()):
                raise ValueError("Missing native warning "+case)
            report_rows=read(native/"KIN_results.csv")
            record=dict(target_pairs=len(pairs),seeds=list(seeds),all_report_fields_equal_to_observed_original=True,
                        checked_fields=totals,diagnostics=sorted(encountered),native_final_rows=[dict(zip(report_rows[0],r)) for r in report_rows[1:]])
            if len(seeds)>1:
                record["outside_runner_up_by_seed"]={str(s):dict(raw=snapshot[REPORTS[0]][1][3],display=snapshot[REPORTS[2]][1][3])
                                                      for s,snapshot in zip(seeds,snapshots)}
            evidence[case]=record
    write(t/"SUMMARY-EDGES.json", dict(status="PASS",jar_sha256=jar,cases=evidence,
          limits="Tied outside-degree labels are compared against actual direct Python subprocess outcomes under seeds 0–5. Counts and scores are checked independently in all three reports."))


if __name__=="__main__":
    main()
