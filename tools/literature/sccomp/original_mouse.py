"""Standalone original-to-packaged qualification using only public Tabula Muris mouse spleen."""
import collections
from concurrent.futures import ThreadPoolExecutor
import csv
import itertools
import math
from pathlib import Path
import subprocess as sp
import sys
import urllib.request
from original_references import publish
from original_runtime import R,environment,save,sha
from original_suite import csv_science

SOURCE="https://raw.githubusercontent.com/czbiohub-sf/tabula-muris/dedd8352d4348150e199162f966f7442976acdd3/00_data_ingest/03_tissue_annotation_csv/Spleen_facs_annotation.csv"
SOURCE_SHA="53b238bd90f4e8b0a0fb0e3bad73103794533468849778c23fe7aef41a7dcb70"
def prepare(mouse):
    mouse.mkdir(mode=0o700,exist_ok=True)
    raw=mouse/"Spleen_facs_annotation.csv"
    if not raw.exists():urllib.request.urlretrieve(SOURCE,raw)
    assert sha(raw)==SOURCE_SHA
    with raw.open() as f:cells=list(csv.DictReader(f))
    assert all(x["tissue"]=="Spleen" and x["mouse.sex"] in ("F","M") for x in cells)
    assert len({x["cell"] for x in cells})==len(cells)
    assignments={x["mouse.id"]:x["mouse.sex"] for x in cells}
    assert all(assignments[row["mouse.id"]]==row["mouse.sex"] for row in cells)
    counts=collections.Counter((x["mouse.id"],x["cell_ontology_class"]) for x in cells)
    totals=collections.Counter(x["mouse.id"] for x in cells)
    groups=sorted({row["cell_ontology_class"] for row in cells})
    for name in ("counts","proportions"):
        with (mouse/(name+".tsv")).open("w") as f:
            row=csv.writer(f,delimiter="\t",lineterminator="\n").writerow
            row(["sample","cell_group","count" if name=="counts" else "proportion","condition"])
            for animal,group in itertools.product(sorted(totals),groups):
                count=counts[animal,group]
                row([animal,group,count if name=="counts" else count/totals[animal],assignments[animal]])
    return raw,dict(samples=len(totals),cells=len(cells),groups=len(groups),group_labels=groups,
                    mouse_sex_counts=dict(collections.Counter(assignments.values())))
def run(root,jar,scale):
    mouse=root/"mouse";table=mouse/(scale+".tsv");d=mouse/("direct-"+scale);p=mouse/("packaged-"+scale)
    flag=scale=="counts"
    def call(argv,log):
        with (mouse/log).open("w") as stream:
            sp.run(argv,stdout=stream,stderr=sp.STDOUT,check=True,env=environment(),cwd=mouse)
    if not (d/"test.rds").exists():
        call([R,"--vanilla",root/"original_direct.R",table,d,"~condition","~1","hmc",str(flag).upper(),"2"],"direct-"+scale+".log")
    call(["java","-jar",jar,"sccomp","original","--"+scale,table,"--composition","~condition","--variability","~1","--method","hmc",
          "--cores","2","--seed","719","--max-sampling-iterations","1000","--remove-outliers",str(flag).lower(),"--out",p],"original-"+scale+".log")
    assert (d/"source-test.tsv").read_bytes()==(p/"results.tsv").read_bytes()
    raw_csvs=collections.Counter(csv_science(f) for f in d.rglob("*.csv"))
    actual_csvs=collections.Counter(csv_science(f) for f in (p/"original").rglob("*.csv"))
    assert raw_csvs==actual_csvs and raw_csvs
    check=mouse/("comparison-"+scale+".tsv")
    call([R,"--vanilla",root/"original_compare.R",d,p,check],"restore-"+scale+".log")
    with check.open() as f:stats=next(csv.DictReader(f,delimiter="\t"))
    n=mouse/("native-"+scale)
    call(["java","-jar",jar,"sccomp","posterior-test","--draws",p/"posterior-draws.tsv.gz","--out",n],"native-"+scale+".log")
    with (d/"source-test.tsv").open() as f:
        direct={(x["cell_group"],x["parameter"]):x for x in csv.DictReader(f,delimiter="\t")}
    count=0;maximum=0
    with (n/"tests.tsv").open() as f:
        for x in csv.DictReader(f,delimiter="\t"):
            v=direct[x["cell_group"],x["parameter"]];prefix="c_" if x["component"]=="composition" else "v_"
            for k in ["lower","effect","upper","pH0","FDR"]:
                diff=abs(float(x[k])-float(v[prefix+k]));assert math.isfinite(diff) and diff<5e-12
                maximum=max(maximum,diff);count+=1
    return dict(input=scale,likelihood="beta_binomial" if flag else "beta",outlier_refit=flag,method="hmc",
        source_table_byte_equal=True,raw_stan_csvs=sum(raw_csvs.values()),raw_stan_draw_values=int(stats["original_draw_values"]),
        tested_coefficient_draws=int(stats["tested_coefficient_draws"]),coefficient_results=int(stats["table_rows"]),
        restored_and_retested=stats["retested_after_relocation"]=="TRUE",native_statistics=count,native_max_abs_error=maximum)
def main(root,jar,expected):
    assert sha(jar)==expected
    mouse=root/"mouse"
    raw,biology=prepare(mouse)
    with ThreadPoolExecutor(3) as pool:
        cloud=pool.submit(publish,(raw,SOURCE))
        cases=list(pool.map(lambda mode:run(root,jar,mode),["counts","proportions"]))
        reference=cloud.result()
    save(root/"ORIGINAL-MOUSE.json",dict(status="PASS",taxon="Mus musculus",tissue="spleen",technology="FACS",
        doi="10.1038/s41586-018-0590-4",source_commit="dedd8352d4348150e199162f966f7442976acdd3",
        jar_sha256=expected,sccomp_release="2.0.0",formula_composition="~condition (female baseline, male coefficient)",
        formula_variability="~1",reference=reference,**biology,profiles=cases,
        scope="Public nonhuman software validation with each animal as one biological sample. Sex is an exploratory benchmark contrast."))
if __name__=="__main__":main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])
