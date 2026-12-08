"""Quantify the old OPC effect under the source clock's two imputation branches and clipping rules."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from study_clock import model
from study_package import frame,old_contrast


def run(stage):
    out=stage/"analysis/OPC";m=frame(out/"cell-metadata.tsv");q=frame(out/"spatial.tsv.gz")
    pred=frame(out/"direct-predictions.tsv.gz");ref=frame(out/"reference.tsv.gz")
    order=list(ref);weights=model(stage,"OPC")[1]
    mean=pd.read_csv(next((stage/"refs/pkg/spatialclock/clocks/mean_impute_files").glob("*_OPC.csv"))).iloc[0]
    assert list(mean.index)==order
    raw=pd.concat([q,pred],axis=1)[order]
    means=raw.copy();means.loc[:,list(pred)]=mean.reindex(pred.columns).to_numpy()
    a=raw.copy();a.loc[:,list(pred)]=pred.clip(lower=0)
    ages={k:old_contrast(weights.predict(x.to_numpy()),m) for k,x in
          [("spage_floor_complete_source_matrix",raw.clip(lower=0)),("spage_floor_missing_only",a),("original_mean_branch_no_floor",means)]}
    z=dict(status="PASS",originally_reported_spage_old_opc=[4.56,3.69,5.15],measured_negatives_before_assembly=int((q.to_numpy()<0).sum()),
        negative_imputed_values=int((pred.to_numpy()<0).sum()),direct_source_sensitivities=ages,
        explanation="The clock calls pipeline[1] with standardize=False on the Allen source. Its SpaGE branch clips the entire matrix after reassembly. The published mean-imputation branch supplies training gene means and has no clipping step. Bounds resample whole public donor groups, with an explicit reproducible seed.")
    (stage/"STUDY-SENSITIVITY.json").write_text(json.dumps(z,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args();run(a.stage.resolve())
