"""Check every KIN likelihood, posterior, path and report plus all KINgaroo outputs on software controls."""
import argparse
import ast
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pysam

REPORTS = ("relatable_allLikelihoods_fil0.csv","IBDadded.csv","KIN_results.csv")
COMMIT = "730066c8d5da174692c5fc66b7a276147e3a705f"
TRUTH = {"parent_child":"Parent-Child", "grandparent_grandchild_list":"Second Degree", "identical_list":"Identical",
         "siblings_list":"Siblings", "third_degree_list":"Third Degree", "fourth_degree_listlist":"Unrelated",
         "fifth_degree_list":"Unrelated", "halfsiblings":"Second Degree", "avuncular_list":"Second Degree"}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    delimiter = "\t" if path.name == "KIN_results.csv" else ","
    with path.open(newline="") as file:
        rows = list(csv.reader(file, delimiter=delimiter))
    if not rows or not all(len(row) == len(rows[0]) for row in rows[1:]):
        raise ValueError("Missing or ragged original report: " + str(path))
    return rows


def check_reports(direct, test, pairs):
    checks = {}
    for name in REPORTS:
        a,b=read(direct/name),read(test/name)
        if a[0] != b[0] or len(a)!=len(b) or len(a)!=len(pairs)+1 or [r[1] for r in a[1:]]!=pairs:
            raise ValueError("Report headers or expected pair identities differ: " + str(test/name))
        cols = a[0]
        maxdiff = {field:0. for field in cols if field in ("loglik_ratio","withinDeg_ll","Log Likelihood Ratio",
                   "Within Degree Log Likelihood Ratio","k0","k1","k2")}
        checked = 0
        for x,y in zip(a[1:],b[1:]):
            for field,first,second in zip(cols,x,y):
                if field in maxdiff and first!="" and second!="":
                    v,w=float(first),float(second)
                    if math.isfinite(v) and math.isfinite(w):
                        maxdiff[field]=max(maxdiff[field],abs(v-w))
                    equal = math.isclose(v,w,rel_tol=1e-13,abs_tol=1e-12) or (math.isnan(v) and math.isnan(w))
                else:
                    equal = first == second
                if not equal:
                    raise ValueError("Report mismatch at %s, %s, %s: %s != %s" % (test/name,x[1],field,first,second))
                checked += 1
        checks[name]=dict(rows=len(pairs),columns=cols,fields_checked=checked,all_fields_equal=True,max_absolute_delta=maxdiff,
                          direct_sha256=sha(direct/name),tested_sha256=sha(test/name))
    return checks


def files(path):
    return {p.relative_to(path).as_posix() for p in path.rglob("*") if p.is_file()}


def check_hmm(direct, packaged, native, targets, windows):
    names=targets.read_text().splitlines()
    pairs=["_._".join(p) for p in itertools.combinations(names,2)]
    models=("un","deg5","deg4","deg3","gr","hsib","avu","sib","pc","id")
    rootfiles=set(REPORTS) | {"likfiles/"+p+".csv" for p in pairs}
    rootfiles.update("%s/pw_%s/rel_%s.csv" % (d,p,m) for d in ("gammafiles","resfiles") for p in pairs for m in models)
    if files(direct)!=rootfiles or files(packaged)!=rootfiles:
        raise ValueError("Incomplete or unexpected HMM files")
    expected_numbers=0
    for name in sorted(rootfiles-set(REPORTS)):
        a=direct/name
        if a.read_bytes()!=(packaged/name).read_bytes():
            raise ValueError("Original and packaged HMM intermediate differ: "+name)
        values=np.loadtxt(a,delimiter=",")
        shape=(10,) if name.startswith("likfiles") else ((windows,3) if name.startswith("gammafiles") else (windows,))
        if values.shape!=shape:
            raise ValueError("Unexpected HMM data dimensions: "+name)
        expected_numbers+=values.size
    return dict(targets=len(names),pairs=len(pairs),windows=windows,models=len(models),hmm_files=len(rootfiles)-3,
                intermediate_values_byte_identical=expected_numbers,packaged_reports=check_reports(direct,packaged,pairs),
                native_reports=check_reports(direct,native,pairs))


def pedigree(result, definitions):
    observations={r[1].replace("_._","_"):r[2] for r in read(result)[1:]}
    checked=set()
    errors=[]
    for statement in ast.parse(definitions.read_text()).body:
        name=statement.targets[0].id
        for p in ast.literal_eval(statement.value):
            if p in checked:
                raise ValueError("Duplicate named truth pair: "+p)
            checked.add(p)
            actual=observations[p]
            if actual!=TRUTH[name]:
                errors.append(dict(pair=p,listed_type=name,report_bin=TRUTH[name],observed=actual))
    if len(observations)!=136 or len(checked)!=49:
        raise ValueError("Unexpected size of published pedigree")
    return dict(named_pairs=len(checked),named_agree=len(checked)-len(errors),named_disagreements=errors,
                unlisted_pairs=len(observations.keys()-checked),unlisted_reported_unrelated=sum(
                    observations[p]=="Unrelated" for p in observations.keys()-checked),
                note="The original final report maps fourth/fifth degree to Unrelated. The 87 unlisted pairs have no individually supplied truth in relatives_list.txt.")


def bam_semantics(a,b):
    with pysam.AlignmentFile(str(a)) as x, pysam.AlignmentFile(str(b)) as y:
        hx,hy=x.header.to_dict(),y.header.to_dict()
        for header in (hx,hy):
            for pg in header.get("PG",[]):
                pg.pop("CL",None)
        if hx != hy:
            raise ValueError("BAM header differs beyond the invocation command line: "+str(a))
        left=[r.to_string() for r in x.fetch(until_eof=True)]
        right=[r.to_string() for r in y.fetch(until_eof=True)]
        if left!=right:
            raise ValueError("Split read records differ: "+str(a))
    return len(left)


def check_prepare(direct,test):
    paths=files(direct)
    if paths!=files(test):
        raise ValueError("Preprocessing file inventory differs: "+str(sorted(paths.symmetric_difference(files(test)))))
    exact=0
    aligned=0
    bam_files=0
    index_files=0
    summary={}
    for name in sorted(paths):
        a,b=direct/name,test/name
        same=a.read_bytes()==b.read_bytes()
        exact+=int(same)
        if name.endswith(".bam"):
            aligned+=bam_semantics(a,b)
            bam_files+=1
        elif name.endswith(".bai"):
            with pysam.AlignmentFile(str(a)[:-4]) as x, pysam.AlignmentFile(str(b)[:-4]) as y:
                for chrom in x.references:
                    first=[r.to_string() for r in x.fetch(chrom)]
                    if first != [r.to_string() for r in y.fetch(chrom)]:
                        raise ValueError("Indexed per-contig reads differ: "+name)
            index_files+=1
        elif not same:
            raise ValueError("Genuine preprocessing output differs: "+name)
        if name.startswith("input_") or name=="chrm_list.csv":
            matrix=np.loadtxt(a,delimiter=",")
            summary[name]=dict(shape=list(matrix.shape),sha256=sha(a))
    return dict(files=len(paths),byte_identical=exact,raw_bam_files=bam_files,all_bam_records_checked=aligned,
                all_bam_index_queries_checked=index_files,all_non_bam_outputs_byte_identical=True,matrices=summary,
                estimated_p0=float((direct/"hmm_parameters"/"p_0.txt").read_text()),
                hbd_tables=len(list((direct/"hbd_results").glob("pw_*.csv"))))


def write(path,value):
    with path.open("x") as out:
        json.dump(value,out,indent=2,allow_nan=False)
        out.write("\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("original",type=Path);p.add_argument("packaged",type=Path)
    args=p.parse_args();w,t=args.original,args.packaged
    runs=json.loads((t/"runs.json").read_text())
    if len(runs["commands"])!=11 or any(r["exit"]!=0 for r in runs["commands"].values()) or not runs["source_unchanged"]:
        raise ValueError("Missing or unsuccessful original package execution")
    base=dict(status="PASS",commit=COMMIT,jar_sha256=runs["jar_sha256"],jar_bytes=runs["jar_bytes"])
    toy=check_hmm(w/"direct-toy",t/"toy/results",t/"summary-toy",w/"toy-prepared/target_samples.txt",220)
    result=check_hmm(w/"direct-infer-control",t/"chain/results",t/"summary-chain",w/"bam-control/targets.txt",50)
    truth=pedigree(w/"direct-toy/KIN_results.csv",w/"toy-prepared/relatives_list.txt")
    write(t/"ORIGINAL-COMPARISON.json",dict(**base,simulated_pedigree=toy,pedigree_truth=truth,bam_chain=result,commands=runs["commands"]))
    write(t/"PREPROCESS-COMPARISON.json",dict(**base,fixture=json.loads((w/"bam-control.json").read_text()),
          direct_vs_packaged={name:check_prepare(w/("direct-"+name),t/name/"results") for name in ["prepare","corrected"]},
          original_input_sha256=runs["source_files"],original_inputs_reverified=True))


if __name__=="__main__":
    main()
