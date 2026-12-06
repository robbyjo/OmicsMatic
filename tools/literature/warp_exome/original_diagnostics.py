"""Validate germline WDL input schemas and retain aggregate evidence for the expected sparse-panel failure."""
import argparse
import json
from pathlib import Path
from original_compare import digest
from original_qualification import EXOME, REVISIONS


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True);p.add_argument("--jar",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();work=a.root/"work";profiles={}
    for v,rev in REVISIONS.items():
        def d(s):return work/("contract-"+v+"-"+s)
        def js(p):return json.loads(p.read_text())
        root=d("validate-exome"); task=d("validate-task"); neg=d("check-contamination")
        assert js(root/"analysis-status.json")=={"status":"completed","exit_code":0} and not (root/"WARNINGS.md").exists()
        assert js(task/"analysis-status.json")["exit_code"]==0
        keys=js(root/"inputs.template.json"); subkeys=js(task/"inputs.template.json")
        assert "WarpTask.input_bam" in subkeys and len(keys)>10
        original=js(work/("direct-"+v)/"c-check-contamination/metadata.json"); package=js(neg/"cromwell-metadata.json")
        assert original["status"]==package["status"]=="Failed" and js(neg/"analysis-status.json")["exit_code"]==2
        failure="Insufficient Available markers"; dlog=next((work/("direct-"+v)/"c-check-contamination").rglob("execution/stderr")).read_text(errors="replace")
        blog=(neg/"task-diagnostics.txt").read_text(errors="replace")
        assert failure in dlog and failure in blog and (neg/"WARNINGS.md").is_file()
        assert original['calls']['WarpTask.Run'][0]['returnCode']==package['calls']['WarpTask.Run'][0]['returnCode']==1
        sparse={}
        import re
        for name,rx in [("reference_sites",r"Number of marker in Reference Matrix:(\d+)"),("shared_sites",r"Number of marker shared with input file:(\d+)"),("after_sanity_check",r"(\d+) SNP markers remained")]:
            sparse[name]=int(re.search(rx,dlog).group(1))
        assert sparse['reference_sites']>sparse['shared_sites']>=sparse['after_sanity_check']>0
        d5327=work/("warp-"+rev)/EXOME/"test_inputs/Scientific/D5327.NA12878.json"
        profiles[v]=dict(root_source_input_sha256=digest(d5327),validated_original_root=True,root_validation_warnings=0,
            root_template_input_fields=len(keys),caller_template_input_fields=len(subkeys),validated_haplotype_caller=True,
            sparse_panel_case=dict(direct_status="Failed",packaged_status="Failed",original_task_exit=1,adapter_exit=2,
                warnings_file=True,diagnostic=failure,counts=sparse,
                action="Supply capture-aligned reads with sufficient coverage across the matched exome-wide marker panel."))
    a.out.write_text(json.dumps(dict(status="PASS",jar_sha256=digest(a.jar),releases=profiles),indent=2)+"\n")


if __name__=="__main__":main()
