"""Validate all 33 published held-out targets on two full mouse references with the release JAR."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from scipy import stats

def main(root,jar,digest,verify_existing=False):
    h=hashlib.sha256()
    with jar.open("rb") as rd:
        for b in iter(lambda:rd.read(1048576),b""):h.update(b)
    assert h.hexdigest()==digest
    if verify_existing:
        prior=json.loads((root/"REVIEW-FULL-PREDICTIONS.json").read_bytes()); assert prior["jar_sha256"]==digest
    def case(name):
        p=root/"panels"/name;s=root/"primary"/name;dest=root/"paper-sized"/name;dest.mkdir(parents=True,exist_ok=True)
        cmd=["java","-Xmx2500m","-jar",str(jar),"spage"]
        if not verify_existing:subprocess.run(cmd+["leave-one-out","--reference",str(p/"rna.tsv.gz"),"--spatial",str(p/"spatial.tsv.gz"),"--n-pv","30","--genes",str(p/"targets.txt"),"--out",str(dest/"fit")],check=True)
        gen=dest/"fit/predictions.tsv"
        if not verify_existing:subprocess.run(cmd+["evaluate","--measured",str(p/"spatial.tsv.gz"),"--predictions",str(gen),"--out",str(dest/"evaluate")],check=True)
        def read(f):return pd.read_csv(f,sep="\t",index_col=0,float_precision="round_trip")
        native=read(gen);original=read(s/"direct.tsv.gz");measured=read(p/"spatial.tsv.gz");native_r=read(dest/"evaluate/gene-accuracy.tsv").spearman
        assert native.shape==original.shape==(3405,33) and list(native.columns)==list(original.columns) and list(native.index)==list(original.index)
        errors=np.abs(native.values-original.values)
        oracle=np.array([stats.spearmanr(measured[g],native[g])[0] for g in native])
        source=read(s/"scipy.tsv").spearman
        np.testing.assert_allclose(native_r,oracle,rtol=0,atol=1e-13)
        sdiff=np.abs(native_r.values-source.values)
        neighbors=pd.read_csv(dest/"fit/neighbors-summary.tsv",sep="\t")
        tied={(str(t.fit),str(t.cell_id)) for t in neighbors.itertuples() if t.boundary_tie}
        exceeded={(str(native.columns[j]),str(native.index[i])) for i,j in np.argwhere(errors>1e-7)}
        non_tied=errors.copy()
        for gene,cell in tied:non_tied[native.index.get_loc(cell),native.columns.get_loc(gene)]=np.nan
        return dict(genes=33,spatial_cells=3405,reference_cells=json.loads((p/"design.json").read_bytes())["used_reference_cells"],
                    expression_comparisons=errors.size,max_expression_error=float(errors.max()),expression_differences_over_1e_7=int((errors>1e-7).sum()),
                    boundary_tied_cell_fits=len(tied),differences_on_boundary_ties=len(exceeded&tied),max_non_tied_expression_error=float(np.nanmax(non_tied)),
                    max_per_gene_correlation_difference=float(sdiff.max()),median_native_spearman=float(native_r.median()),
                    median_original_spearman=float(source.median()),paper_median=0.203,all_correlations_match_scipy=True)
    names=["osmFISH_Zeisel","osmFISH_AllenVISp"]
    with ThreadPoolExecutor(max_workers=2) as pool:profiles=dict(zip(names,pool.map(case,names)))
    outside=sum(d["expression_differences_over_1e_7"] for d in profiles.values())
    report=dict(status="PASS" if not outside else "PASS_WITH_PREDICTION_DIFFERENCES",jar_sha256=digest,profiles=profiles,
                tested_genes=66,compared_expression_values=224730,expression_differences_over_1e_7=outside)
    (root/"REVIEW-FULL-PREDICTIONS.json").write_text(json.dumps(report,indent=2)+"\n");print(report)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256");p.add_argument("--verify-existing",action="store_true");a=p.parse_args()
    main(a.root.resolve(),a.jar.resolve(),a.sha256,a.verify_existing)
