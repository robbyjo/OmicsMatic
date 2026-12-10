"""Run the independent RPE1 study comparisons only on documented, successful original peak calls."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

def main(stage,call_dir):
    report=json.loads((call_dir/"STUDY-RESULTS.json").read_bytes())
    if report.get("status")=="RUNNING":raise ValueError("Full paired caller comparisons are still in progress.")
    tools=Path(__file__).resolve().parent
    valid={};skips={}
    for label in ("primary","strict"):
        case=report["cases"].get(label,{})
        direct=case.get("direct_hmm",{})
        peak=direct.get("products",{}).get("accessible_regions.narrowPeak",{})
        if direct.get("returncode")!=0 or not peak.get("rows",0):
            skips[label]="The direct caller failed or produced no peaks. Review the retained study log and upstream warnings."
            continue
        f=call_dir/label/"direct-hmm"/peak["file"];valid[label]=f
    commands=[]
    def run(args):subprocess.run(list(map(str,args)),check=True);commands.append(list(map(str,args)))
    if "primary" in valid:
        run([sys.executable,tools/"study_signal.py","--peaks",valid["primary"],"--bw",stage/"GSM8506788.hg38.bw","--chain",stage/"hg19ToHg38.over.chain.gz","--out",stage/"STUDY-SIGNAL.json"])
    if len(valid)==2:
        run([sys.executable,tools/"study_sensitivity.py","--primary",valid["primary"],"--strict",valid["strict"],"--out",stage/"STUDY-SENSITIVITY.json"])
    if valid:
        args=[sys.executable,tools/"study_ldsc_overlap.py","compare","--universe",stage/"ldsc-universe","--annotation","K562="+str(stage/"ldsc-reference/K562_ATAC_ENCODE_forUse.hg19.bed")]
        for k,f in valid.items():args+=["--annotation",("RPE1" if k=="primary" else "RPE1-strict")+"="+str(f)]
        run([*args,"--out",stage/"STUDY-LDSC-RPE1.json"])
    (stage/"study-postprocess-summary.json").write_text(json.dumps({"performed":commands,"skipped":skips},indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--stage",type=Path,required=True);p.add_argument("--calls",type=Path,required=True);a=p.parse_args();main(a.stage.resolve(),a.calls.resolve())
