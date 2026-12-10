"""Compare P190's released example to the five public GTEx v8 splicing datasets."""
import argparse
import collections
import csv
import gzip
import io
import json
import tarfile
from pathlib import Path

TISSUES=("Brain_Cerebellum","Heart_Left_Ventricle","Lung","Liver","Whole_Blood")

def group(phenotype):
    ch,lo,hi,cluster,gene=phenotype.split(":")
    return gene.split(".")[0],(ch,int(lo),int(hi))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("genes","adjusted","gtex","out"):
        ap.add_argument("--"+name,type=Path,required=True)
    a=ap.parse_args()
    with gzip.open(a.genes,"rt") as f:
        study=[l.split() for l in f]
    with a.adjusted.open() as f:
        best={int(r["input_row"])-1 for r in csv.DictReader(f,delimiter="\t") if r["column"]=="lambda_7.5" and r["significant"]=="TRUE"}
    by_key=collections.defaultdict(set)
    by_junction=[]
    for i,row in enumerate(study):
        uid=row[6].split(":")
        assert uid[1]==row[0] and len(uid)==5 and row[7].startswith("chr22_") and row[7].endswith("_b38")
        lo,hi=map(int,uid[-1].split("-"))
        by_junction.append((row[1],lo,hi))
        by_key[row[0],row[7]].add(i)
    groups={"all_rows":set(range(len(study))),"BH_0_05_at_lambda_7_5":best}
    results={}
    with tarfile.open(a.gtex) as tar:
        for tissue in TISSUES:
            base="GTEx_Analysis_v8_sQTL/"+tissue+".v8."
            def source(suffix):
                return csv.DictReader(io.TextIOWrapper(gzip.GzipFile(fileobj=tar.extractfile(base+suffix)),encoding="utf8"),delimiter="\t")
            tested=set()
            genome_sgenes=set()
            sgene=set()
            lead=set()
            pair_rows=set()
            offsets=collections.defaultdict(set)
            counts=collections.Counter()
            for r in source("sgenes.txt.gz"):
                counts["all_gene_rows"]+=1
                if float(r["qval"])<=.05:
                    genome_sgenes.add(r["gene_id"].split(".")[0])
                if r["gene_chr"]!="chr22":continue
                stable,junction=group(r["phenotype_id"])
                if r["gene_id"].split(".")[0]!=stable:raise ValueError("External gene annotations disagree")
                tested.add(stable)
                if float(r["qval"])<=.05:
                    sgene.add(stable)
                    lead.update(by_key.get((stable,r["variant_id"]),()))
            for r in source("sqtl_signifpairs.txt.gz"):
                counts["all_signifpair_rows"]+=1
                if not r["variant_id"].startswith("chr22_"):continue
                counts["chr22_signifpair_rows"]+=1
                stable,junction=group(r["phenotype_id"])
                for i in by_key.get((stable,r["variant_id"]),()):
                    pair_rows.add(i)
                    q=by_junction[i]
                    if junction[0]==q[0] and abs(junction[1]-q[1])<=1 and abs(junction[2]-q[2])<=1:
                        offsets[(junction[1]-q[1],junction[2]-q[2])].add(i)
            per={}
            for label,indices in groups.items():
                genes={study[i][0] for i in indices}
                per[label]={"author_rows":len(indices),"author_distinct_genes":len(genes),"genes_tested_by_GTEx":len(genes&tested),
                            "genes_significant_in_GTEx":len(genes&sgene),"source_rows_with_identical_GTEx_significant_lead_gene_variant":len(indices&lead),
                            "source_rows_with_gene_variant_in_GTEx_significant_pairs":len(indices&pair_rows),
                            "distinct_gene_variant_keys_in_GTEx_significant_pairs":len({(study[i][0],study[i][7]) for i in indices&pair_rows}),
                            "identical_gene_variant_and_both_junction_endpoints":len(indices&offsets[(0,0)]),
                            "endpoint_offset_sensitivity":[{"GTEx_minus_MAJIQ_left":x,"GTEx_minus_MAJIQ_right":y,"source_rows":len(indices&offsets[x,y])} for x in (-1,0,1) for y in (-1,0,1)]}
            results[tissue]={"external_counts":dict(counts),"distinct_genome_wide_sgenes_q_le_0_05":len(genome_sgenes),"distinct_chr22_genes_tested":len(tested),"distinct_chr22_sgenes_q_le_0_05":len(sgene),"overlap":per}
    a.out.write_text(json.dumps({"status":"PASS","P190_panel":"Released chr22 aggregate with unspecified tissue; printed gene/variant/allele/build identifiers. No comparison of directional effects.",
                                  "GTEx_comparator":"v8 public LeafCutter summary tables. Exact GRCh38 allele and stable Ensembl gene keys. Each tissue provides a separate external comparison. P190 uses its own quantification, exclusions, covariates and QTL window.",
                                  "tissues":results},indent=2)+"\n")

if __name__=="__main__":
    main()
