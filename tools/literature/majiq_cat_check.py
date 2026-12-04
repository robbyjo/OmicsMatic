"""Independently compare the Java S4/S5 study output with a relational event join."""
import csv
import json
import sqlite3
import statistics
from pathlib import Path


def tsv(path):
    with Path(path).open() as f:
        yield from csv.DictReader(f,delimiter="\t")


def main():
    panel=set(Path("panel/expressed-genes.txt").read_text().splitlines())
    tissues=set(Path("figure-tissues.txt").read_text().splitlines())
    cats=["Cells - Cultured fibroblasts","Cells - EBV-transformed lymphocytes","Whole Blood"]
    db=sqlite3.connect(":memory:")
    for name,file,selected in (("consistent","table_s4.txt",tissues),("inadequate","table_s5.txt",set(cats))):
        db.execute(f"CREATE TABLE {name} (t TEXT,g TEXT,l TEXT,j TEXT)")
        db.executemany(f"INSERT INTO {name} VALUES (?,?,?,?)",
                       ((r["tissue"],r["gene_name"],r["lsv_id"],r["junction_id"]) for r in tsv(file)
                        if r["gene_name"] in panel and r["tissue"] in selected))
    db.execute("CREATE INDEX events ON inadequate(g,l,j,t)")
    expected={}
    for cat in cats:
        expected[cat]={(t,g):v for t,g,v in db.execute("""
            SELECT s.t,s.g,max(CASE WHEN i.t IS NULL THEN 0 ELSE 1 END)
            FROM consistent s LEFT JOIN inadequate i ON s.g=i.g AND s.l=i.l AND s.j=i.j AND i.t=?
            GROUP BY s.t,s.g""",(cat,))}
    native={(r["tissue"],r["gene_name"]):[int(r[c]) for c in cats] for r in tsv("figure/gene-tissue.tsv")}
    for i,c in enumerate(cats):
        assert {g:v[i] for g,v in native.items()}==expected[c]
    results=list(tsv("figure/tissue-cat.tsv"))
    assert len(results)==len(tissues)*len(cats)==30
    for r in results:
        flags=[v for (t,g),v in expected[r["accessible_tissue"]].items() if t==r["tissue"]]
        assert len(flags)==int(r["consistent_genes"]) and sum(flags)==int(r["inadequate_genes"])
        assert abs(100*statistics.mean(flags)-float(r["percent_inadequate"]))<1e-12
    missing=set(Path("figure/genes-without-consistent-events.txt").read_text().splitlines())
    assert missing==panel-{g for t,g in native}
    overall=list(tsv("original/tissue-summary.tsv"))
    assert len(overall)==53
    means={k:statistics.mean(float(r[k]) for r in overall) for k in ("consistent_genes","inadequate_any","inadequate_all","percent_any","percent_all")}
    report=dict(panel=len(panel),target_tissues=len(tissues),accessible_tissues=cats,tissue_comparisons=len(results),
                consistent_gene_tissue_pairs=len(native),gene_tissue_cat_flags=len(native)*len(cats),
                mismatched_flags=0,panel_symbols_without_consistent_events=len(missing),
                paper_range_percent=[6,16],computed_range_percent={c:[min(float(r["percent_inadequate"]) for r in results if r["accessible_tissue"]==c),
                    max(float(r["percent_inadequate"]) for r in results if r["accessible_tissue"]==c)] for c in cats},
                fibroblasts_lowest_in_regions=sum(min((float(r["percent_inadequate"]),r["accessible_tissue"]) for r in results if r["tissue"]==t)[1]==cats[0] for t in tissues),
                all_53_tissues=means,original_publication_means=dict(consistent_genes=9966,inadequate_any=3925,
                    inadequate_all=609,percent_any=40.2,percent_all=6.3))
    Path("validation.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
