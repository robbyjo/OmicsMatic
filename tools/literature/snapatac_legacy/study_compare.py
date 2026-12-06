"""Write aggregate scientific concordance and original-study differences without exporting per-cell results."""
import argparse
import collections
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from study_references import hashfile
from study_released_scores import compare
from study_k562 import chr22, location

STATS = ["beta", "stde", "zvalue", "Pval", "logPval"]


def load_json(path):
    return json.loads(path.read_text())


def table(path):
    return pd.read_csv(path, sep="\t", float_precision="round_trip", keep_default_na=False)


def admitted(out):
    status = load_json(out/"analysis-status.json")
    assert status["exit_code"] == 0 and status["status"] in {"completed","completed-with-warnings"}
    warnings = out/"WARNINGS.md"
    lines = warnings.read_text().splitlines() if warnings.exists() else []
    return {"status":status["status"],"exit_code":0,"warnings_present":warnings.exists(),
            "warnings_report_fitted_probabilities_near_zero_or_one":any("0 or 1" in v for v in lines)}


def mouse(study, refs):
    direct, packaged = study/"P043-direct",study/"P043-final-diffusion"
    result = {"admission":admitted(packaged), "tables":{}}
    for filename in ["regression","eigenvalues","diffusion","neighbors","umap"]:
        orig, cli = direct/(filename+".tsv"), packaged/(filename+".tsv")
        x, y = table(orig), table(cli)
        result["tables"][filename] = {"rows":len(x),"columns":len(x.columns),"all_fields_equal":x.equals(y),
                                      "byte_identical":orig.read_bytes()==cli.read_bytes()}
    assert all(v["all_fields_equal"] for v in result["tables"].values())
    full=collections.Counter()
    with (refs/"P043-cellmeta.txt").open() as stream:
        for record in csv.DictReader(stream,delimiter="\t"):
            full[record["NeuronTransmitter"]]+=1
    rounded={"Glut":998000,"GABA":384000,"NN":959000}
    labels=table(study/"P043-input"/"labels.tsv").set_index("cell")
    near=table(packaged/"neighbors.tsv")
    near=near.loc[near.cell!=near.neighbor]
    def agreement(col):
        a=labels[col].loc[near.cell].to_numpy();b=labels[col].loc[near.neighbor].to_numpy()
        counts=labels[col].value_counts().to_numpy(dtype=float)
        marginal=float(np.sum(counts*(counts-1))/(len(labels)*(len(labels)-1)))
        return {"levels":len(counts),"matched_labels":int((a==b).sum()),"edges":len(a),
                "fraction_matching":float((a==b).mean()),"chance_without_replacement":marginal}
    return {"preparation":load_json(study/"P043-input"/"preparation.json"),"direct_vs_packaged":result,
            "paper_comparison":{"full_metadata_cells":sum(full.values()),"full_transmitter_counts":dict(full),
                 "figure_1c_reported_rounded_nuclei":rounded,"all_three_rounded_totals_match":all(round(full[k],-3)==v for k,v in rounded.items()),
                 "published_labels_on_regenerated_graph":{key:agreement(key) for key in ["transmitter","subclass"]},
                 "per_cell_global_figure_coordinates_available":False,"whole_atlas_embedding_replayed":False}}


def score_comparison(truth, actual):
    assert np.array_equal(truth[["gene","feature"]].to_numpy(),actual[["gene","feature"]].to_numpy())
    fields=compare(truth,actual,STATS,1e-7,1e-8)
    return {"rows":len(truth),"full_ordered_keys_equal":True,"rtol":1e-7,"atol":1e-8,"fields":fields,
            "all_fields_within_tolerance":all(x["different"]==0 for x in fields.values())}


def historical_contrast(release, actual):
    historical=pd.DataFrame(list(chr22(release)))
    historical["feature"]=[location(x) for x in historical.to_dict("records")]
    historical=historical.rename(columns={"TargetGene":"gene","z":"zvalue","p":"Pval","sd":"stde"})
    for field in ("beta","zvalue","Pval"):
        historical[field]=historical[field].astype(float)
    key=["gene","feature"]
    both=historical.merge(actual,on=key,how="inner",suffixes=("_whole","_query"))
    z1,z2=both.zvalue_whole,both.zvalue_query
    return {"historical_chr22_rows":len(historical),"regenerated_rows":len(actual),"overlapping_keys":len(both),
             "historical_only":len(historical)-len(both),"regenerated_only":len(actual)-len(both),
             "z_signs_agree":int(((z1>0)==(z2>0)).sum()),"z_spearman":float(spearmanr(z1,z2)[0]),
             "z_within_1e_minus_7":int(np.isclose(z1,z2,rtol=1e-7,atol=1e-8).sum())}


def k562(study, refs):
    original=study/"P153-original"
    assert (original/"session.txt").is_file()
    truth=table(original/"default.tsv")
    result={}
    files={"links":"default","links-r":"default","links-pairs":"uniform"}
    actual={}
    for mode,kind in files.items():
        out=study/("P153-final-"+mode)
        actual[mode]=table(out/"links.tsv")
        if kind=="uniform":
            truth=table(original/"uniform.tsv")
        result[mode]=dict(score_comparison(truth,actual[mode]),admission=admitted(out))
    result["all_fields_within_tolerance"]=all(r["all_fields_within_tolerance"] for r in result.values())
    return {"preparation":load_json(study/"P153-input"/"preparation.json"),"direct_vs_packaged":result,
            "historical_scores":load_json(study/"P153-source-scores.json"),
            "tutorial_vs_full_7821_cell_study":{k:historical_contrast(refs/name,actual[k]) for k,name in
               [("links","P153-Xu-default.tsv.gz"),("links-pairs","P153-Xu-scores.tsv.gz")]},
            "historical_filtered_7821_cell_input_matrix_available":False}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["study_root","references","jar","out"]:p.add_argument(name,type=Path)
    a=p.parse_args(); x=mouse(a.study_root,a.references); y=k562(a.study_root,a.references)
    doc={"status":"PASS" if y["direct_vs_packaged"]["all_fields_within_tolerance"] else "NUMERIC_DIFFERENCES",
         "jar_sha256":hashfile(a.jar),"original_SnapATAC_version":"1.0.0","P043":x,"P153":y}
    a.out.write_text(json.dumps(doc,indent=2,allow_nan=False)+"\n")
