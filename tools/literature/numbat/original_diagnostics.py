"""Test actionable prerequisites, bad inputs, real tabular inference and missing/incomplete upstream artifacts."""
import json
import os
from pathlib import Path
import subprocess as sp
import sys
import csv
from original_compare import args,run_jar
from original_runtime import R,save,sha

def main(r,jar,h,final=False,qualified=False):
    assert sha(jar)==h
    inputs=r/"diagnostics"
    d=r/("diagnostics-qualified" if qualified else "diagnostics-final" if final else "diagnostics");d.mkdir(exist_ok=True)
    if not final and not qualified:sp.run([R,"--vanilla",r/"original_controls.R",r],check=True)
    base=dict(args(r,"chr5"),rscript=R)
    outcomes=[]
    def check(name,code,needle="",**changes):
        path=d/name
        if path.exists():actual=json.loads((path/"analysis-status.json").read_text())["exit_code"]
        else:actual=run_jar(jar,path,dict(base,**changes),d/(name+".log"))
        assert actual==code,(name,code,actual)
        warnings=(path/"WARNINGS.md").read_text() if (path/"WARNINGS.md").exists() else ""
        assert needle.lower() in warnings.lower(),(name,"missing warning")
        if code:
            assert not (path/"fit-status.tsv").exists() and not (path/"original").exists()
        outcomes.append(dict(control=name,code=code,expected=needle or "complete measured input"))
        return path
    check("missing-r",3,"--rscript",rscript=d/"absent-R")
    check("missing-counts",3,"--counts",counts=d/"absent-counts")
    check("missing-library",3,"--r-library",**{"r-library":d/"missing-lib"})
    check("uninstalled-numbat",3,"Install numbat 1.4.2",rscript="/usr/bin/Rscript")
    check("unsupported-genome",2,"hg19 or hg38",genome="hg37")
    check("invalid-transition",2,"--transition-prob",**{"transition-prob":"1"})
    check("fractional-umi",2,"integer UMI",counts=inputs/"noninteger-counts.rds")
    check("missing-required-columns",2,"Missing phased allele columns",alleles=inputs/"missing-allele-columns.rds")
    check("unphased-alleles",2,"prephased heterozygous",alleles=inputs/"unphased.rds")
    check("wrong-barcodes",2,"No allele cell IDs",alleles=inputs/"wrong-cell.rds")
    check("impossible-ad",2,"AD <= DP",alleles=inputs/"bad-count.rds")
    stub=d/"successful-empty-interpreter";stub.write_text("#!/bin/sh\nexit 0\n");stub.chmod(0o700)
    check("silent-empty",2,"Missing Numbat fit-status",rscript=stub)
    wait=d/"slow-interpreter";wait.write_text("#!/bin/sh\nexec sleep 20\n");wait.chmod(0o700)
    check("time-limit",2,"timeout-seconds",rscript=wait,**{"timeout-seconds":"1"})
    if final or qualified:
        dest=r/("qualified-real-tsv" if qualified else "final-real-tsv")
        assert "All segments supplied the baseline" in (dest/"WARNINGS.md").read_text()
        outcomes.append(dict(control="real-tsv",code=0,expected="all-segment baseline substitution and complete measured input"))
    else:dest=check("real-tsv",0,"Original get_allele_bulk",counts=inputs/"counts.tsv.gz",reference=inputs/"reference.tsv.gz",alleles=inputs/"alleles.tsv.gz")
    with (dest/"fit-status.tsv").open() as f:row=next(csv.DictReader(f,delimiter="\t"))
    assert row["status"]=="complete" and int(row["final_cells"])==173
    def assignments(p):
        with p.open() as f:return {x["cell"]:(x["clone_opt"],x["compartment_opt"]) for x in csv.DictReader(f,delimiter="\t")}
    assert assignments(r/"direct-chr5/clone_post_1.tsv")==assignments(dest/"original/clone_post_1.tsv")
    name="ORIGINAL-QUALIFIED-DIAGNOSTICS.json" if qualified else "ORIGINAL-FINAL-DIAGNOSTICS.json" if final else "ORIGINAL-DIAGNOSTICS.json"
    save(r/name,dict(status="PASS",jar_sha256=h,controls=outcomes,tsv_cell_assignments_identical_to_RDS=173,
        scope="Actual Numbat on three compressed TSV inputs recovers the same clone and compartment for all 173 cells. Failure/skip cases withhold partial scientific output. The independent high-LLR no-final-fit result is in ORIGINAL-COMPARISON.json."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3],"--final" in sys.argv[4:],"--qualified" in sys.argv[4:])
