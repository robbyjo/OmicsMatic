"""Compare native CIBERSORTx preparation and downstream abundance summaries with public human data."""
import argparse
import collections
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import urllib.request

COMMIT = "8b8d8db6ed44ea1978173db6cdaa71a1b914ad1d"
BASE = f"https://raw.githubusercontent.com/uab-cgds-worthey/mecfs-cohort-analysis/{COMMIT}/dge-analysis/"
SOURCES = {
    "cell_fractions.csv": "data/CIBERSORTx_Job2_output/CIBERSORTx_Job2_Results.csv",
    "summary_category.csv": "output/deconvolution/job2/Job2_CellTypeSummary_By_Category.csv",
    "summary_group.csv": "output/deconvolution/job2/Job2_CellTypeSummary_ByGroup.csv",
    "group_tests.csv": "output/deconvolution/job2/Job2_GroupComparisonResults.csv",
    "metadata.csv": "output/deconvolution/job2/Job2_CellTypeProportions_Merged.csv",
    "analysis.Rmd": "analysis/deconvolution.Rmd",
}
PHENOTYPES = {"vRG": "vRG", "oRG": "oRG", "tRG": "tRG", "OPC": "OPC", "Microglia": "MG"}


def digest(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def read_csv(p, delimiter=","):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def tabs(p, rows):
    with p.open("w", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def run(jar, operation, out, *args):
    command = ["java", "-Xmx1800m", "-jar", str(jar), "cibersortx", operation, *map(str,args),
               "--out", str(out)]
    subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
    return out


def error(actual, expected):
    if actual in ("NA", "NaN", "") or expected in ("NA", "NaN", ""):
        assert actual in ("NA", "NaN", "") and expected in ("NA", "NaN", "")
        return 0
    return abs(float(actual)-float(expected))


def blood(work, jar, refs, oracle_r):
    raw = read_csv(refs/"cell_fractions.csv")
    meta = read_csv(refs/"metadata.csv")
    original = {r["CGDSID"]: r for r in meta}
    assert list(original) and {r["Mixture"] for r in raw} == set(original)
    proofs = {}
    for field, published in (("Category","summary_category.csv"),("Affected","summary_group.csv")):
        groups = work/(field + ".tsv")
        tabs(groups, [("mixture","group"),*((r["Mixture"],original[r["Mixture"]][field]) for r in raw)])
        contrast = work/(field+"-contrasts.tsv")
        group_order = sorted({r[field] for r in meta})
        pairs = list(itertools.combinations(group_order,2))
        tests = [(a,b,alternative) for a,b in pairs for alternative in
                 (("two.sided",) if field=="Affected" else ("less","greater","two.sided"))]
        tabs(contrast,[("first","second","alternative"),*tests])
        adj = "contrast" if field=="Affected" else "cell-type"
        args = ["--fractions",refs/"cell_fractions.csv","--groups",groups,"--p-below","0.05",
                "--omnibus","true","--contrasts",contrast,"--adjust-by",adj]
        out = run(jar,"summarize-fractions",work/("blood-"+field),*args)
        kept = read_csv(out/"fractions.tsv","\t")
        assert raw == kept
        catalog = read_csv(out/"group-summary.tsv","\t")
        by_key = {(r["group"],r["cell_type"]):r for r in catalog}
        reported = read_csv(refs/published)
        assert len(by_key)==len(catalog)==len(reported)
        mx = 0
        for row in reported:
            x = by_key[(row[field],row["CellType"])]
            assert int(x["n"])==int(row["n"])
            mx = max(mx,error(x["mean"],row["mean"]),error(x["sd"],row["sd"]))
        assert mx<1e-12
        comparisons = {"published_rows":len(reported),"all_n_equal":True,"max_mean_sd_error":mx}
        if field=="Affected":
            native = {r["cell_type"]:r for r in read_csv(out/"contrasts.tsv","\t")}
            author = read_csv(refs/"group_tests.csv")
            assert len(author)==len(native)
            pmax = max(error(r["p"],native[r["CellType"]]["p_value"]) for r in author)
            qmax = max(error(r["p.adj"],native[r["CellType"]]["q_bh"]) for r in author)
            assert pmax<1e-12 and qmax<1e-12,(pmax,qmax)
            comparisons.update(published_tests=len(author),max_p_error=pmax,max_q_error=qmax)
        oracle = work/("oracle-"+field)
        oracle.mkdir()
        subprocess.run(["Rscript","--vanilla",str(oracle_r),str(refs/"cell_fractions.csv"),str(groups),str(contrast),
                        adj,str(oracle)], check=True,stdout=subprocess.DEVNULL)
        for table, keys, fields in [
            ("contrasts",["cell_type","first","second","alternative"],["W","p_value","q_bh"]),
            ("omnibus",["cell_type"],["chi_squared","df","p_value"]),
        ]:
            actual=read_csv(out/(table+".tsv"),"\t")
            expected=read_csv(oracle/(table+".tsv"),"\t")
            assert len(actual)==len(expected)
            maxerr=0
            for a,e in zip(actual,expected):
                assert all(a[k]==e[k] for k in keys)
                maxerr=max(maxerr,max(error(a[k],e[k]) for k in fields))
            assert maxerr<1e-10,(table,maxerr)
            comparisons[table+"_oracle"]={"rows":len(expected),"all_keys_equal":True,"max_error":maxerr}
        proofs[field]=comparisons
    return {"mixtures":len(raw),"cell_types":len(raw[0])-4,"all_rows_retained_at_p_below_0_05":True,
            "all_original_mixture_cells_and_diagnostics_equal":True,"comparisons":proofs}


def cortex(work, jar, expr, labels):
    classes=work/"classes.tsv"
    tabs(classes,[("source","phenotype"),*PHENOTYPES.items()])
    out=run(jar,"prepare-reference",work/"cortex","--expression",expr,"--labels",labels,
            "--cell-column","Cell","--label-column","WGCNAcluster","--classes",classes,"--gene-id","after-pipe")
    metadata=read_csv(labels,"\t")
    by_id={r["Cell"]:r["WGCNAcluster"] for r in metadata}
    audit=read_csv(out/"cells.tsv","\t")
    native_counts=read_csv(out/"phenotypes.tsv","\t")
    with gzip.open(expr,"rt") as source,(out/"reference.tsv").open() as result:
        cells=source.readline().rstrip("\r\n").split("\t")[1:]
        assert len(cells)==len(set(cells))==len(audit)==len(by_id)
        include=[i for i,c in enumerate(cells) if by_id[c] in PHENOTYPES]
        phenotypes=[PHENOTYPES[by_id[cells[i]]] for i in include]
        assert result.readline().rstrip("\r\n").split("\t")==["GeneSymbol",*phenotypes]
        sums=[0.0]*len(include)
        genes=0
        for raw,output in itertools.zip_longest(source,result):
            assert raw is not None and output is not None
            x=raw.rstrip("\r\n").split("\t"); v=output.rstrip("\r\n").split("\t")
            assert v[0]==x[0].rsplit("|",1)[1]
            projected=[x[i+1] for i in include]
            assert v[1:]==projected
            sums=[a+float(b) for a,b in zip(sums,projected)]
            genes+=1
    totals=dict(zip([cells[i] for i in include],sums))
    for c,row in zip(cells,audit):
        assert row["cell"]==c and row["source"]==by_id[c]
        if c in totals:
            assert row["status"]=="included" and float(row["expression_sum"])==totals[c]
        else:
            assert row["status"] in {"excluded_by_class_map","unlabelled"} and row["expression_sum"]=="NA"
    counts=collections.Counter(phenotypes)
    assert {r["phenotype"]:int(r["cells"]) for r in native_counts}==dict(counts)
    return {"input_cells":len(cells),"selected_cells":len(phenotypes),"gene_rows":genes,"phenotypes":dict(counts),
            "expression_fields":genes*len(phenotypes),"all_ordered_symbols_and_source_value_text_equal":True,
            "all_source_cell_joins_and_expression_sums_equal":True,"input_sha256":{"expression":digest(expr),"metadata":digest(labels)},
            "scope":"Five literal UCSC annotations. This independently selected control does not reconstruct the eight historical clusters."}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("work","jar","expression","labels","oracle-r","receipt"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    args.work.mkdir(parents=True,exist_ok=True)
    refs=args.work/"refs"
    refs.mkdir(exist_ok=True)
    for name,path in SOURCES.items():
        target=refs/name
        if not target.is_file(): target.write_bytes(urllib.request.urlopen(BASE+path).read())
    report={"status":"PASS","jar_sha256":digest(args.jar),"source_commit":COMMIT,
            "cortex_reference":cortex(args.work,args.jar,args.expression,args.labels),
            "human_whole_blood":blood(args.work,args.jar,refs,args.oracle_r),
            "public_blood_sources":[{"file":k,"url":BASE+v,"bytes":(refs/k).stat().st_size,"sha256":digest(refs/k)}
                                    for k,v in SOURCES.items()]}
    args.receipt.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
