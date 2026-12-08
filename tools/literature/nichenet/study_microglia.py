"""Keep decimal-display, gene-set-threshold and single-symbol mapping checks distinct."""
import argparse
import hashlib
import json
from pathlib import Path
from scipy.stats import spearmanr
from study_package import activities, invoke, tables


def run(stage,jar,checksum):
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==checksum
    root=stage.resolve()/"analysis";d=root/"F2h-focus";published=tables(root/"F2h/published.tsv")
    names=[x["ligand"] for x in published]
    model_names=(d/"ligands.txt").read_text().splitlines()
    assert [(a,b) for a,b in zip(names,model_names) if a!=b]==[("Ccn1","Cyr61")]
    out={}
    for mode in ("positive","above-quarter"):
        opts=dict(model=d/"model.tsv.gz",geneset=d/(mode+".txt"),background=d/"background.txt",
                  ligands=d/"ligands.txt",**{"rank-by":"pearson"})
        ja=invoke(jar,d,"native-"+mode,"activity",opts)
        orig=invoke(jar,d,"original-"+mode,"original",dict(opts,**{"r-library":Path.home()/".local/opt/omicsmatic/nichenet/2.2.0/R-library"}))
        n=activities(tables(ja/"activities.tsv"))
        direct=activities(tables(d/(mode+"-direct.tsv")))
        adapter=activities(tables(orig/"activities.tsv"))
        assert n.keys()==adapter.keys()==direct.keys()
        err=max(abs(n[l][m]-direct[l][m]) for l in n for m in n[l])
        err2=max(abs(adapter[l][m]-direct[l][m]) for l in n for m in n[l])
        assert err<5e-9 and err2<5e-12
        literal=[float(x["pearson"]) for x in published]
        adjusted=[x*.1 if x>.7 else x for x in literal]
        pred=[n[k]["pearson"] for k in model_names]
        out[mode]=dict(modeled_positive_genes=len((d/(mode+".txt")).read_text().splitlines()),modeled_ligands=len(n),
            pearson_Ccn1_as_Cyr61=n["Cyr61"]["pearson"],max_native_direct_error=err,max_adapter_direct_error=err2,
            rank_correlation_with_printed_cell_colors=float(spearmanr(adjusted,pred)[0]),
            rank_correlation_with_literal_worksheet=float(spearmanr(literal,pred)[0]))
    report=dict(status="PASS_WITH_STUDY_LIMITS",jar_sha256=checksum,original_source="nichenetr 2.2.0 applied to the 2019 prior with its version-1 orthology map.",
        panel="Fig 2h",bounds="The Fig 2d caption states FDR <= 0.05. Enrichment is evaluated at positive log fold change or, as an explicit separate sensitivity, above 0.25. One missing fold change remains missing. Both use all tested, modeled genes.",
        single_explicit_alias="https://www.ncbi.nlm.nih.gov/gene/16007",results=out)
    (stage/"STUDY-MICROGLIA.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);p.add_argument("--sha256",required=True)
    a=p.parse_args();run(a.stage,a.jar,a.sha256)
