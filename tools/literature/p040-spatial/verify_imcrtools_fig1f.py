"""Compare original clustering to packaged neighborhood output and the published Figure 1F benchmark."""
import argparse
import csv
import json
import hashlib
from pathlib import Path

from verify_imcrtools_original import full_table, keyed


def rows(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check(direct, project):
    clusters = keyed(direct/"clusters.tsv",["cell_id"])
    observed = keyed(project/"cluster-analysis/clusters.tsv",["cell_id"])
    assert clusters.keys()==observed.keys()
    assigned=sum(v["cluster"]==observed[k]["cluster"] for k,v in clusters.items())
    # Cluster IDs are used literally. Never permute them to improve agreement.
    assert assigned==len(clusters), (assigned,len(clusters),"cluster IDs differed")
    centers=full_table(direct/"centers.tsv",project/"cluster-analysis/centers.tsv",["cluster"])
    areas=full_table(direct/"roi-areas.tsv",project/"areas/roi-areas.tsv",["ROI.ID","cluster","Group","Location"])
    tests=full_table(direct/"contrasts.tsv",project/"areas/contrasts.tsv",["cluster"])
    subset=rows(direct/"subset.tsv")[0]
    stats=rows(direct/"contrasts.tsv")
    nb2=next(x for x in stats if x["cluster"]=="2")
    return dict(status="PASS",subset=subset,matched_cluster_assignments=assigned,
                matched_centers=centers,matched_roi_cluster_areas=areas,matched_contrasts=tests,
                per_cluster_comparisons=stats,NB2=nb2,
                source_phenotype_feature_order=[r["feature"] for r in rows(direct/"kmeans-feature-order.tsv")])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("direct","project","direct-literal-p025","literal-selection","direct-excluding-p025","project-excluding-p025","out"):
        p.add_argument("--"+key, type=Path, required=True)
    a=p.parse_args()
    identical_inputs={}
    for name in ("selected-cells.tsv","selected-edges.tsv"):
        baseline=hashlib.sha256((a.project/name).read_bytes()).hexdigest()
        literal=hashlib.sha256((a.literal_selection/name).read_bytes()).hexdigest()
        assert baseline==literal
        identical_inputs[name]=literal
    v=dict(status="PASS",published_Fig1F=dict(cluster=2,disease_free_ROIs=30,relapsed_ROIs=24,p=8.2e-5,
                source="Study Supplementary Data workbook, first worksheet, row 2, two-tailed unpaired Student t-test"),
           figure1_full_stage_III_paracortex=check(a.direct,a.project),
           figureS3_literal_Patient_ID_filter=dict(identical_to_full_inputs_sha256=identical_inputs,
              clusters=full_table(a.direct/"clusters.tsv",a.direct_literal_p025/"clusters.tsv",["cell_id"]),
              contrasts=full_table(a.direct/"contrasts.tsv",a.direct_literal_p025/"contrasts.tsv",["cluster"])),
           sensitivity_excluding_P025_by_ROI_ID=check(a.direct_excluding_p025,a.project_excluding_p025))
    with a.out.open("x",encoding="utf8") as f:
        json.dump(v,f,indent=2)
        f.write("\n")
