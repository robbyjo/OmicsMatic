"""Validate original SVG geometry, orthogonal outcomes and the released manual review table."""
import argparse
import concurrent.futures
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from review_geometry import read_svg
from review_truth import hg002_truth, supplement
from review_verdicts import check


def digest(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def write(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")


def compare(work,direct):
    n=0
    for file,expected in direct.items():
        with (work/file).open() as f: observed=list(csv.reader(f,delimiter="\t"))[1:]
        assert len(observed)==len(expected), (file,len(observed),len(expected))
        for i,(row,want) in enumerate(zip(observed,expected)):
            assert len(row)==len(want)
            for j,(x,y) in enumerate(zip(row,want)):
                if isinstance(y,float): equal=math.isclose(float(x),y,rel_tol=2e-15,abs_tol=1e-14)
                elif isinstance(y,bool): equal=x==str(y).lower()
                else: equal=x==str(y)
                assert equal, (file,i,j,x,y)
                n+=1
    return n


def main():
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("--jar",type=Path)
    p.add_argument("--out",default="qualified");p.add_argument("--threads",type=int,default=3);args=p.parse_args()
    root=args.root.resolve(); assert (root/".feature-owner").is_file()
    dest=root/args.out
    if args.jar: dest.mkdir()
    def run(op,key,flag,input,expected):
        if not args.jar: return 0
        cmd=["java","-Xmx768m","-jar",str(args.jar.resolve()),"reviewer",op,"--"+flag,str(input),"--out",str(dest/key)]
        with (dest/(key+".log")).open("w") as log:
            subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
        return compare(dest/key,expected)
    verdicts,summary,source=check(root)
    verdict_cells=run("review-verdicts","verdicts","input",root/"refs/author-table.tsv",verdicts)
    rows={r["Sample"]:r for r in source}
    truth,excluded=hg002_truth(root)
    def evaluate(pair):
        panel,file=pair;table=read_svg(file)
        key=file.stem if panel=="author" else file.parent.name+"-"+file.stem
        size=run("pileup-summary",key,"svg",file,table)
        totals=Counter(plots=1,panels=len(table["haplotypes.tsv"]),visible_bands=len(table["alleles.tsv"]),
              displayed_repeat_bases=len(table["positions.tsv"]),all_table_cells_matched=size,
              unique_matches=sum(a[7] for a in table["alleles.tsv"]),ambiguous_matches=sum(a[8] for a in table["alleles.tsv"]),
              gray_bases=sum(a[9] for a in table["alleles.tsv"]))
        if panel=="author":
            r=rows[key]
            expected=[int(r[k]) for k in ("EH_short","EH_long") if r[k].isdigit()]
            actual=[a[3] for a in table["alleles.tsv"] if a[1]==1]
            totals["numerically_recorded_EH_alleles"]+=len(expected)
            totals["first_visible_band_genotype_matches_source_EH_sizes"]+=sorted(expected)==sorted(actual)
            disease_bands=[a[3] for a in table["alleles.tsv"] if (a[2]=="GAA" if r["Locus"].startswith("FXN ") else a[1]==1)]
            if sorted(expected)==sorted(disease_bands): totals["disease_band_genotype_matches_EH"]+=1
            else:
                totals["disease_band_genotype_differs_EH"]+=1
                totals["different_genotypes_"+r["Locus"].split()[0]]+=1
            totals["disease_band_alleles_matching_EH_sizes"]+=sum(x==y for x,y in zip(sorted(expected), sorted(disease_bands)))
        else:
            locus=file.stem.split(".")[1]
            with (file.parent/"plot.metrics.tsv").open() as m:
                metrics={r["VariantId"]:r for r in csv.DictReader(m,delimiter="\t")}
            j=json.loads((file.parent/"genotypes.json").read_text())["LocusResults"][locus]["Variants"]
            for ident,var in j.items():
                if "RepeatUnit" not in var: continue
                motif=var["RepeatUnit"]
                bands=[a for a in table["alleles.tsv"] if a[2]==motif]
                copies=sorted(a[3] for a in bands)
                underlying=sorted(map(int,var["Genotype"].split("/")))
                assert copies==underlying,(key,motif,copies,underlying)
                assert copies==sorted(map(int,metrics[ident]["Genotype"].split("/")))
                depths=sorted(float(a) for a in metrics[ident]["AlleleDepth"].split("/"))
                assert len(bands)==len(depths)
                totals["metric_depth_within_half_printed_unit"]+=sum(abs(x-y)<=.00500001 for x,y in zip(sorted(a[6] for a in bands),depths))
                totals["original_EH_and_REViewer_size_alleles"]+=len(copies)
                if locus in truth:
                    assert copies==truth[locus], (key,truth[locus],copies)
                    totals["assembly_diploid_genotypes_exact"]+=1
                    totals["assembly_alleles_exact"]+=len(copies)
        return panel,totals
    files=[("author",f) for f in sorted((root/"published").glob("*/*.svg"))]
    files += [(f.parent.name,f) for f in sorted((root/"hg002").glob("HG002-*/plot.*.svg"))]
    totals={}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as pool:
        for panel,count in pool.map(evaluate,files):
            totals.setdefault(panel,Counter()).update(count)
    assert totals["author"]["plots"]==133 and len(truth)==4 and len(totals)==6
    record=dict(status="PASS",DOI="10.1186/s13073-022-01085-z",figure_source_commit="6902c07af6bc8b3501fb48e298edc767941a5199",
          verdicts=summary,orthogonal_supplement=supplement(root),plots=totals,HG002_distinct_truth_loci=len(truth),
          HG002_exclusion_reasons=sorted(excluded.values()),total_plots=len(files),verdict_table_cells_compared=verdict_cells,
          method="Independent XML grid enumeration and published S1, study assembly and laboratory tables. HG002 truth uses phased PASS edits in fully Tier 1 covered single-repeat regions with 20 bp flanks.")
    if args.jar: record["jar_sha256"]=digest(args.jar)
    write(root/("REVIEW-PACKAGE.json" if args.jar else "REVIEW-DIRECT.json"),record)

if __name__=="__main__": main()
