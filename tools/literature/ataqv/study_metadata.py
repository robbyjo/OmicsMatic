"""Verify public retained-nucleus metrics and published donor/cell-class totals, releasing aggregate results only."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import openpyxl
import numpy as np
import pandas as pd
from study_prepare import digest


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);a=p.parse_args()
    out=a.root/"rds";rds=out/"study.rds";extract=out/"nuclei-metadata.private.rds"
    if not extract.exists():
        subprocess.run(["Rscript","--vanilla","-e","z=readRDS(commandArgs(TRUE)[1]);saveRDS(attr(z,'meta.data'),commandArgs(TRUE)[2])",
                        rds,extract],check=True)
    private=out/"study-filtered-metrics.private.tsv"
    fields=["well","CB","barcode","demuxlet_sample_id","celltype_RNA_perwell","celltype_dXRNA_res.0.25_harmony","nCount_peaks","nFeature_peaks","FRiP","TSS.enrichment","frequency_count","reads_count","nCount_RNA","nFeature_RNA"]
    cmd="a=commandArgs(TRUE);x=readRDS(a[1]);stopifnot(ncol(x)==56);write.table(x[,a[-(1:2)]],a[2],sep='\\t',row.names=FALSE,quote=FALSE)"
    subprocess.run(["Rscript","--vanilla","-e",cmd,extract,private,*fields],check=True)
    m=pd.read_csv(private,sep="\t",dtype={"demuxlet_sample_id":"str"})
    aliases={"Hepatocytes":"Hepatocytes","LSEC":"LSEC","Mesenchymal":"Mesenchymal","Kupffer":"Kupffer","NK-T":"NKT","Cholangiocytes":"Cholangiocytes","B cells":"Bcells"}
    src=a.root/"mmc2.xlsx"; workbook=openpyxl.load_workbook(src,read_only=True,data_only=True)
    ws=workbook.worksheets[0].values;next(ws);next(ws);hdr=next(ws)
    all_rows=[dict(zip(hdr,v)) for v in ws if v[0] is not None];workbook.close()
    published={str(v["sample_id"]):v for v in all_rows};active=set(m["demuxlet_sample_id"])
    def measure_counts(label):
        mm=m.groupby(["demuxlet_sample_id",label]).size()
        errors=[int(mm.get((donor,cell),0))-int(published[donor]["n_"+col] or 0) for donor in sorted(active) for cell,col in aliases.items()]
        return {"cell_counts_compared":len(errors),"identical":sum(i==0 for i in errors),"max_abs":max(map(abs,errors))}
    means={}
    for k,v in [("avg_peaks","nFeature_peaks"),("avg_fragments_in_peaks","nCount_peaks"),("avg_UMIs","nCount_RNA"),("avg_genes","nFeature_RNA")]:
        e=[];values=m.groupby("demuxlet_sample_id")[v].mean()
        for donor in active:
            if published[donor][k] is not None:e.append(float(values[donor])-float(published[donor][k]))
        means[k]={"n":len(e),"candidate_RDS_column":v,"max_abs":max(map(abs,e)),"within_half_unit":sum(abs(x)<=.5 for x in e)}
    q={}
    for col in ("nCount_peaks","nFeature_peaks","FRiP","TSS.enrichment"):
        data=m[col].to_numpy()
        q[col]={"minimum":float(data.min()),"q25":float(np.quantile(data,.25)),
                "median":float(np.median(data)),"q75":float(np.quantile(data,.75)),"maximum":float(data.max())}
    checks={"FRiP_at_most_0.15":int(sum(m.FRiP<=.15)),"nCount_peaks_at_most_500":int(sum(m.nCount_peaks<=500)),
            "TSS_enrichment_at_most_2":int(sum(m["TSS.enrichment"]<=2))}
    report={"source":"Published public GEO GSE296875 Seurat object and supplemental Table S1 (mmc2.xlsx)",
            "rds_source":json.loads((out/"source.json").read_text()),"supplement_table_sha256":digest(src),
            "retained_nuclei":len(m),"metadata_fields":56,"wells":int(m.well.nunique()),"retained_donors":len(active),"table_S1_donors":len(all_rows),
            "Table_S1_nuclei_counts_exact":sum(len(x)==int(published[str(d)]["n_cells"]) for d,x in m.groupby("demuxlet_sample_id")),
            "Table_S1_cell_counts":{c:measure_counts(c) for c in ("celltype_RNA_perwell","celltype_dXRNA_res.0.25_harmony")},
            "Table_S1_candidate_mean_comparisons":means,"source_RDS_field_summaries":q,"source_RDS_threshold_checks":checks,
            "well1_retained_nuclei":int(sum(m.well=="well1")),"well1_donors":int(m.loc[m.well=="well1","demuxlet_sample_id"].nunique()),
            "limitations":"Fig S2 and these fields are per-nucleus; the paper identifies Signac and the separate bulk-liver peak definition for single-nucleus filtering. The public metadata do not contain the original grouped ataqv JSON. Discrepancies with a candidate threshold or mean are retained; published filtering need not use the same count definition as the field inspected."}
    (a.root/"STUDY-METADATA.private.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
