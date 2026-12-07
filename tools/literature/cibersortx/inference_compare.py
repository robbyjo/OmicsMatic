"""Check the packaged relative-fraction solver against an original run, R, known mixtures and pure cells."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def rows(path, key):
    with path.open(encoding="utf-8-sig") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    result = {r[key]:r for r in records}
    if len(result) != len(records):
        raise ValueError(f"Duplicated {key} in {path}")
    return result


def pearson(a, b):
    mean_a, mean_b = sum(a)/len(a), sum(b)/len(b)
    square_a = sum((x-mean_a)**2 for x in a)
    square_b = sum((y-mean_b)**2 for y in b)
    return sum((x-mean_a)*(y-mean_b) for x,y in zip(a,b))/math.sqrt(square_a*square_b)


def compare(current, source, fields):
    if set(current)!=set(source):
        raise ValueError("Sample identifiers differ")
    differences = [abs(float(current[s][f])-float(source[s][f])) for s in current for f in fields]
    if not differences or not all(math.isfinite(d) for d in differences):
        raise ValueError("Expected finite reported values")
    return {"values":len(differences),"maximum_absolute_error":max(differences)}


def known(name):
    return name.lower().replace("-","").replace("_","").replace(" ","")


def run(refs, work, jar, java, rscript):
    work.mkdir()
    reference = work/"reference"
    oracle = Path(__file__).with_name("inference_oracle.R")
    r = subprocess.run([rscript,"--vanilla",oracle,refs,reference],check=True,text=True,capture_output=True)
    result = {"status":"PASS","jar_sha256":hashlib.sha256(jar.read_bytes()).hexdigest(),
              "R_oracle":r.stdout.strip(),"scope":"Relative fractions, supplied linear signature, batch correction disabled, zero permutations.",
              "cases":{}}
    names = {"pbmc":("signature.tsv",reference/"pbmc-mixture.tsv"),"pbmc_qn":("signature.tsv",reference/"pbmc-mixture.tsv"),
             "breast":("signature_matrix_major.txt",refs/"pseudobulk_mixture_major.txt"),
             "pure":("signature_matrix_major.txt",refs/"pure_cell_major.txt")}
    counts = {}
    with (refs/"pseudobulk_mixture_counts_major.txt").open(encoding="utf-8-sig") as handle:
        for row in csv.DictReader((line for line in handle if line.strip()),delimiter="\t"):
            count = int(row["cellcount"])
            sample = counts.setdefault(row["name"],{})
            label = known(row["annotation"])
            if label in sample or count<0:
                raise ValueError("Invalid deposited cell count")
            sample[label] = count
    for name,(signature,mixture) in names.items():
        out=work/name
        subprocess.run([java,"-jar",jar,"cibersortx","fractions","--signature",refs/signature,
                        "--mixture",mixture,"--quantile-normalization",str(name=="pbmc_qn").lower(),"--out",out],
                       check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        actual, expected = rows(out/"fractions.tsv","Mixture"),rows(reference/(name+"-reference.tsv"),"Mixture")
        fits = rows(out/"fits.tsv","Mixture")
        cells = [f for f in next(iter(expected.values())) if f not in {"Mixture","Correlation","RMSE","Nu"}]
        d=compare(actual,expected,cells+["Correlation","RMSE"])
        if d["maximum_absolute_error"]>1e-5 or not all(float(fits[k]["nu"])==float(v["Nu"]) for k,v in expected.items()):
            raise ValueError(f"{name} independent R comparison differs: {d}")
        if any(float(row["P-value"])!=9999 for row in actual.values()):
            raise ValueError("Published untested sentinel changed")
        record = {"samples":len(actual),"cell_types":len(cells),"all_selected_nu_equal_R":True,"R_comparison":d}
        if name=="pbmc":
            original=rows(refs/"fractions.tsv","Mixture")
            d = compare(actual,original,cells+["P-value","Correlation","RMSE"])
            if d["maximum_absolute_error"]>1e-6: raise ValueError("Original CIBERSORTx output differs")
            record["original_CIBERSORTx_result"] = d
        if name=="breast":
            if set(counts)!=set(actual) or len(actual)!=100: raise ValueError("Benchmark sample IDs differ")
            if {known(f) for f in cells}!={k for group in counts.values() for k in group}: raise ValueError("Missing cell class")
            totals = {sid:sum(g.values()) for sid,g in counts.items()}
            baseline = {}
            for f in cells:
                obs=[counts[s].get(known(f),0)/totals[s] for s in actual]
                pred=[float(actual[s][f]) for s in actual]
                baseline[f]={"pearson_r":pearson(pred,obs),
                             "mean_absolute_error":sum(abs(x-y) for x,y in zip(pred,obs))/len(obs)}
            record["deposited_known_composition"] = baseline
            record["cells_per_mixture_range"] = [min(totals.values()),max(totals.values())]
        if name=="pure":
            matches={known(f):f for f in cells}
            if set(matches)!={known(s) for s in actual}: raise ValueError("Pure cell source labels differ")
            record["pure_cell_diagonal_fractions"]={s:float(v[matches[known(s)]]) for s,v in actual.items()}
            record["largest_fraction_is_source_type"] = sum(known(max(cells,key=lambda f:float(v[f])))==known(s)
                                                            for s,v in actual.items())
        result["cases"][name]=record
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("refs","work","jar","report"):
        parser.add_argument("--"+arg,type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    a=parser.parse_args()
    output=run(a.refs.resolve(),a.work.resolve(),a.jar.resolve(),a.java,a.rscript)
    a.report.write_text(json.dumps(output,indent=2)+"\n",encoding="utf8")
    print({k:v["R_comparison"] for k,v in output["cases"].items()})
