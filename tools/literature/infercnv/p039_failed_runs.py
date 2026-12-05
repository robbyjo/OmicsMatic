"""Retain the failed R 4.2.3 P039 attempts and their authentic pre-Bayesian study states privately."""
import argparse
import json
import os
from pathlib import Path
import tempfile

from p039_run import COHORTS, sha
from retain_p039 import copy_verified


def retain(work,destination):
    if not destination.is_absolute() or destination.exists():
        raise ValueError("Choose a new absolute private destination")
    destination.parent.mkdir(parents=True,mode=0o700,exist_ok=True)
    if destination.parent.resolve()!=destination.parent:
        raise ValueError("Unexpected private archive path")
    stage=Path(tempfile.mkdtemp(prefix=".r42-failed-",dir=destination.parent))
    products={}
    reason="assignment of an object of class"
    for cohort in COHORTS:
        direct=work/(cohort+"-direct")
        staged=work/(cohort+"-original-staged-checkpoints")
        packed=work/(cohort+"-packaged")
        sources=[work/(cohort+"-"+n) for n in ("launch.log","package-launch.log","checkpoint-retention.log")]
        sources.extend(packed/n for n in ("manifest.yaml","infercnv.log","WARNINGS.md"))
        for record in (sources[0],packed/"WARNINGS.md"):
            text=record.read_text()
            if not all(x in text for x in (reason,"cnv_regions","factor")):
                raise ValueError("Different failure reason in "+str(record))
        for base in (direct,staged):
            if (base/"run.final.infercnv_obj").exists() or any(base.rglob("MCMC_inferCNV_obj.rds")):
                raise ValueError("Previously failed job now contains a final fit")
            sources.append(base/"14_invert_log_transformHMMi6.infercnv_obj")
            for suffix in ("cell_groupings","genes_used.dat","pred_cnv_genes.dat","pred_cnv_regions.dat","infercnv_obj"):
                sources.append(base/("17_HMM_predHMMi6.hmm_mode-samples."+suffix))
        for path in sources:
            if path.resolve()!=path or path.is_symlink(): raise ValueError("Linked source file")
            rel=path.relative_to(work)
            products[rel.as_posix()]=copy_verified(path,stage/rel)
    info=dict(paper="P039",status="failed before obtaining posterior probabilities",R="4.2.3",infercnv="1.3.3",
              affected_runs=4,reason="Original inferCNV tried to assign character CNV region identifiers to its factor S4 slot.",
              action="Use the historical R 4.0.5 runtime with its tested strings-as-factors setting for the full Bayesian pipeline.",
              qualification="These four historical attempts do not provide a fitted Bayesian result. Their native pre-HMM and unfiltered HMM scientific products remain available.",
              products=products)
    (stage/"MANIFEST.json").write_text(json.dumps(info,indent=2)+"\n")
    expected=sha(stage/"MANIFEST.json");os.rename(stage,destination)
    if sha(destination/"MANIFEST.json")!=expected or destination.stat().st_mode&0o077:
        raise ValueError("Final archive integrity or permissions changed")
    return dict(private_destination=str(destination),manifest_sha256=expected,files=len(products),
                logical_bytes=sum(v["bytes"] for v in products.values()),affected_runs=4,status=info["status"],reason=info["reason"],
                recovery="Use MANIFEST.json to locate and verify each historical output. Keep these failed attempts separate from the R 4.0.5 study pairs.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("work","destination","receipt"): p.add_argument(name,type=Path)
    a=p.parse_args();os.umask(0o077)
    if a.receipt.exists(): p.error("Choose a new receipt")
    record=retain(a.work.resolve(strict=True),a.destination)
    with a.receipt.open("x") as f:
        json.dump(record,f,indent=2);f.write("\n")
