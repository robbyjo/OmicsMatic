"""Check the deposited P009 age-bin compositions against original Pearson estimates and the notebook figure."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

# Readable numerical annotations from notebook cell 5. A marker obscures some digits.
DISPLAY = {
    "Neuron-Excitatory": (0.19,-0.27,0.59), "Neuron-Inhibitory": (-0.59,-0.82,-0.20),
    "Neuron-MSN": (None,-0.82,-0.20), "Astrocyte": (0.17,-0.30,None), "Microglia": (0.64,0.27,0.84),
    "Oligodendrocyte": (0.69,0.36,0.87), "OPC": (-0.71,-0.88,-0.39), "Endothelial": (-0.03,-0.47,0.41),
    "Pericyte": (-0.36,-0.69,0.10), "VSMC": (-0.22,-0.60,0.25), "VLMC": (0.15,-0.32,0.55),
    "Ependymal": (-0.13,-0.54,None), "Neuroblast": (-0.89,-0.96,-0.74), "NSC": (-0.93,-0.97,-0.82),
    "Macrophage": (0.07,None,0.50), "Neutrophil": (0.43,-0.01,0.73), "T cell": (0.72,0.40,0.88),
    "B cell": (-0.56,-0.80,-0.15),
}


def prepare(panel, dest):
    import scipy
    from scipy import stats
    if scipy.__version__ != "1.8.0":
        raise ValueError("Use the original SciPy 1.8.0 reference")
    if hashlib.sha256(panel.read_bytes()).hexdigest() != "5eb0313c6d71e0a58eda34cbf9cc9b7b07514bc8de5f245f715c72c3c4065e38":
        raise ValueError("Supply the verified P009 age and cell-type composition table")
    by_age = {}
    with panel.open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            age, kind = float(row["age"]),row["cell_type"]
            profile = by_age.setdefault(age,{})
            if kind in profile or row["mice"] != "1":
                raise ValueError("Unexpected age or mouse membership")
            proportion = int(row["cells"])/int(row["all_cells"])
            if float(row["proportion"]) != proportion:
                raise ValueError("Proportion disagrees with original cells")
            profile[kind] = proportion
    ages = sorted(by_age)
    kinds = sorted(DISPLAY)
    if len(ages) != 20 or any(set(by_age[a]) != set(kinds) for a in ages):
        raise ValueError("Incomplete 20-age, 18-cell-type input")
    dest.mkdir(exist_ok=False)
    with (dest/"matrix.tsv").open("w",newline="") as f, (dest/"pairs.tsv").open("w",newline="") as g:
        matrix, pairs = (csv.writer(s,delimiter="\t",lineterminator="\n") for s in (f,g))
        matrix.writerow(["sample","age",*kinds])
        matrix.writerows([[str(a),a,*[by_age[a][k] for k in kinds]] for a in ages])
        pairs.writerow(["feature_a","feature_b"])
        pairs.writerows([["age",k] for k in kinds])
    z = stats.norm.ppf(1-(1-0.95)/2)
    with (dest/"original.tsv").open("w",newline="") as f:
        t=csv.writer(f,delimiter="\t",lineterminator="\n")
        t.writerow(["feature_a","feature_b","n","statistic","pvalue","ci_low","ci_high"])
        for k in kinds:
            r,p=stats.pearsonr(ages,[by_age[a][k] for a in ages])
            width=z/math.sqrt(len(ages)-3)
            t.writerow(["age",k,len(ages),r,p,math.tanh(math.atanh(r)-width),math.tanh(math.atanh(r)+width)])


def compare(original, native):
    with original.open() as f, native.open() as g:
        a,b=(list(csv.DictReader(s,delimiter="\t")) for s in (f,g))
    if len(a) != 18 or len(b) != len(a):
        raise ValueError("Incomplete set of cell types")
    outputs=["statistic","pvalue","ci_low","ci_high"]
    maxima={k:0.0 for k in outputs}
    figures=[]
    for x,y in zip(a,b):
        if any(x[k]!=y[k] for k in ("feature_a","feature_b","n")):
            raise ValueError("Cell label or tested sample count differs")
        for k in outputs:
            error=abs(float(x[k])-float(y[k]))
            if not math.isfinite(error) or error>1e-12:
                raise ValueError("Original and native outputs differ for "+x["feature_b"]+" "+k)
            maxima[k]=max(maxima[k],error)
        for k,shown in zip(("statistic","ci_low","ci_high"),DISPLAY[x["feature_b"]]):
            if shown is not None:
                observed=round(float(y[k]),2)
                figures.append(dict(cell_type=x["feature_b"],quantity=k,reported=shown,reconstructed=observed,match=observed==shown))
    return dict(status="PASS",reference_version="1.8.0",ages=20,cell_types=18,native_values_compared=72,
                maximum_absolute_error=maxima,readable_figure_values=len(figures),
                matching_figure_values=sum(row["match"] for row in figures),figure_comparison=figures,
                source_notebook_commit="6fc8c3fb245d52b0c5b7abcc06e9d781d950169c",
                source_notebook_sha256="72d018956b7a791ab836a3bab9dc417016d529dffd6d6c1160e912d9c5e9670d",
                original_figure_sha256="14abc599ee38c8e3c153b1687c1796bcd74f83a7fd215af952cdc9a76dd2e13d")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    subs=parser.add_subparsers(dest="operation",required=True)
    p=subs.add_parser("prepare"); p.add_argument("panel",type=Path); p.add_argument("out",type=Path)
    c=subs.add_parser("compare"); c.add_argument("original",type=Path); c.add_argument("native",type=Path); c.add_argument("out",type=Path)
    args=parser.parse_args()
    if args.operation=="prepare":
        prepare(args.panel,args.out)
    else:
        report=compare(args.original,args.native)
        with args.out.open("x",encoding="utf8") as f:
            json.dump(report,f,indent=2);f.write("\n")
        print(json.dumps({k:v for k,v in report.items() if k!="figure_comparison"}))
