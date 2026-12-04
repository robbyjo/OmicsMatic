"""Compare native and original corto scores and retain all five published tumor endpoints."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import correlation, covariance, mean, variance


def digest(p):
    with p.open("rb") as h:
        return hashlib.file_digest(h,"sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8",newline="") as f:
        entries=csv.DictReader(f,delimiter="\t")
        keys=list(entries.fieldnames or ())
        if keys!=["sample_id","Progenitors","CellCycle","CholSource","CholConsum"]:
            raise ValueError("Cohort score orientation or ordered signatures differ")
        ids=[];values={k:[] for k in keys[1:]}
        for row in entries:
            ids.append(row["sample_id"])
            for k in values:
                v=float(row[k])
                if not math.isfinite(v):
                    raise ValueError("Nonfinite observed cohort score")
                values[k].append(v)
    if len(ids)!=79 or len(set(ids))!=79:
        raise ValueError("Cohort sample identities differ")
    return ids,values


def compare(source,jar,native_prefix="native-"):
    prep=json.loads((source/"TCGA-PREPARATION.json").read_bytes())
    answers={}
    for scale in ("xena-log2","inverse-rsem"):
        rows={}
        native=source/(native_prefix+scale)/"scores.tsv"
        ids,java=table(native)
        for v in ("1.2.2","1.2.4"):
            reference=source/"original"/(v+"-"+scale+".tsv")
            r_ids,original=table(reference)
            if r_ids!=ids:
                raise ValueError("Sample order changed: "+v)
            errors={k:max(abs(x-y) for x,y in zip(java[k],original[k])) for k in original}
            if max(errors.values())>1e-8:
                raise ValueError("Native and original values differ: "+str(errors))
            rows[v]=dict(per_signature_max_abs_error=errors,original_sha256=digest(reference),compared_scores=4*len(ids))
        x,y=java["CholConsum"],java["CholSource"]
        mx,my=mean(x),mean(y)
        slope=covariance(x,y)/variance(x)
        java["CholScore"]=[b-my-slope*(a-mx) for a,b in zip(x,y)]
        endpoints={}
        for k,published in prep["original_figure_correlations"].items():
            a,b=k.split("/");observed=correlation(java[a],java[b])
            endpoints[k]=dict(observed=observed,published=published,difference=observed-published)
        answers[scale]=dict(original_releases=rows,ordered_samples_identical=True,native_sha256=digest(native),
            sample_ids_sha256=hashlib.sha256(("\n".join(ids)+"\n").encode()).hexdigest(),
            published_pearson_comparisons=endpoints,all_five_match_reported_precision=all(abs(r["difference"])<5e-7 for r in endpoints.values()))
    return dict(paper="P117",samples=79,signatures=4,features=20530,minsize=2,cohort_scale=True,
        native_jar_sha256=digest(jar),prepared_input_sha256=prep["prepared_sha256"],
        source_metadata="TCGA-PREPARATION.json",signatures_in_public_matrix=prep["signature_membership"],
        results=answers,
        interpretation="Both original implementations and the Java scorer ran on identical ordered inputs. Differences from the authors' five correlations are retained for each scale. The source archive lacks their intermediate tumor expression matrix and the exact preprocessing remains unresolved.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("input","jar","out"):
        parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--native-prefix",default="native-")
    args=parser.parse_args()
    result=compare(args.input,args.jar,args.native_prefix)
    with args.out.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2);f.write("\n")
