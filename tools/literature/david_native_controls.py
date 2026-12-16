"""Compare four genuine archived DAVID reports, an original fuzzy worked example and packaged diagnostics."""
from argparse import ArgumentParser
from collections import defaultdict
from math import isclose, log10
from pathlib import Path
import json
import re
import subprocess
from david_native_human import digest, exact, near, table, write_lines


def call(args, op, dest, options, rc=0):
    cmd=[args.java,"-jar",args.jar,"david",op,*options,"--out",dest,"--no-config","--no-log"]
    proc=subprocess.run(cmd,capture_output=True)
    if proc.returncode!=rc:raise ValueError((dest.name,rc,proc.returncode,proc.stderr[-900:]))
    status=json.loads((dest/"analysis-status.json").read_bytes())
    if status["exit_code"]!=rc:raise ValueError(status)


def parse(source):
    rows=[]
    groups={}
    current=None
    for line in source.read_text(encoding="utf8").splitlines():
        if not line.strip():continue
        fields=line.split("\t")
        if fields[0].startswith("Annotation Cluster "):
            current=fields[0].split()[-1]
            groups[current]=float(fields[1].split(":")[1])
        elif fields[0]=="Category":header=fields
        else:rows.append((current,dict(zip(header,fields,strict=True))))
    return rows,groups


def archived(args, source):
    rows,scores=parse(source)
    mapped={round(100*int(r["Count"])/float(r["%"])) for _,r in rows}
    if len(mapped)!=1:raise ValueError("Inconsistent mapped roster")
    mapped=mapped.pop()
    margins=args.output/(source.stem+".tsv")
    names=("Category","Term","Count","List Total","Pop Hits","Pop Total")
    payload=[]
    for g,r in rows:
        items=[r[n] for n in names]
        if scores:items.append(g)
        payload.append("\t".join(items))
    header="category\tterm\tcount\tlist_total\tpop_hits\tpop_total"
    if scores:header+="\tcluster"
    write_lines(margins,[header,*payload])
    out=args.output/source.stem
    call(args,"rescore",out,["--input",margins,"--mapped-total",str(mapped)])
    observed={(r["category"],r["term"]):r for r in table(out/"chart.tsv")}
    if observed.keys()!={(r["Category"],r["Term"]) for _,r in rows}:raise ValueError("Different archived terms")
    log_errors=[]
    mass_match=tail_match=0
    per_cluster=defaultdict(list)
    for group,r in rows:
        actual=observed[r["Category"],r["Term"]]
        x,n,k,N=(int(r[n]) for n in names[2:])
        fisher=exact(N,k,n,x)[0]
        ease,mass=exact(N,k,n-1,x-1)
        if x==1:ease=1.0
        for field,expected in (("fisher_p",fisher),("ease_p",ease),("jackknife_mass_p",mass),
                               ("percent",float(r["%"])),("fold_enrichment",float(r["Fold Enrichment"]))):
            if not near(float(actual[field]),expected):raise ValueError((source.name,r["Term"],field,actual[field],expected))
        if actual["benjamini"]!="NA" or actual["bonferroni_sidak"]!="NA":raise ValueError("Partial report correction")
        p=float(r["PValue"])
        err=abs(log10(ease)-log10(p))
        log_errors.append(err)
        tail_match+=err<=1e-7
        mass_match+=abs(log10(mass)-log10(p))<=1e-7
        per_cluster[group].append((p,ease))
    retrieved=table(out/"clusters.tsv") if scores else []
    if len(retrieved)!=(len(rows) if scores else 0):raise ValueError("Fuzzy memberships differ")
    for actual,(group,r) in zip(retrieved,rows):
        if (actual["cluster"],actual["category"],actual["term"])!=(group,r["Category"],r["Term"]):
            raise ValueError("Membership identity or order differs")
        values=per_cluster[group]
        score=-sum(log10(q) for p,q in values)/len(values)
        if not near(float(actual["enrichment_score"]),score):raise ValueError((group,score,actual))
    historical_group_matches=sum(isclose(scores[k],-sum(log10(p) for p,_ in v)/len(v),abs_tol=1e-7)
                                 for k,v in per_cluster.items() if k is not None)
    return dict(source_sha256=digest(source),positive_term_rows=len(rows),distinct_terms=len(observed),
                groups=len(scores),mapped_ids=mapped,package_exact_fisher_ease_mass_checks=3*len(rows),
                historical_ease_matching_upper_tail_within_1e_7_log10=tail_match,
                historical_ease_matching_mass_within_1e_7_log10=mass_match,
                maximum_historical_ease_log10_difference=max(log_errors),
                historical_scores_matching_geometric_mean_of_displayed_p=historical_group_matches)


def worked_example(args):
    doc=args.example.read_bytes()
    if digest(args.example)!="5874b6342b5d4c22e55e24c92e75fcf40fb40bd65a90c678f9ed7a6805f94329":
        raise ValueError("Wrong original cluster example")
    patterns=dict((k.decode(),v.decode().split("\x07")) for k,v in re.findall(rb"gene ([a-h])\x07([01](?:\x07[01]){14})\x07",doc))
    if len(patterns)!=8:raise ValueError("Incomplete published example")
    features=[f"t{n+1}" for n in range(15)]
    genes=args.output/"example-genes.txt"
    anno=args.output/"example-members.tsv"
    write_lines(genes,features)
    write_lines(anno,["category\tterm\tgene"]+[f"example\t{k}\t{g}" for k,values in patterns.items()
                                              for g,bit in zip(features,values,strict=True) if bit=="1"])
    out=args.output/"example"
    opts=["--genes",genes,"--background",genes,"--annotations",anno,"--similarity","0.35","--overlap","0"]
    call(args,"cluster",out,[*opts,"--kappa-precision","two-decimals"])
    groups=defaultdict(set)
    for r in table(out/"clusters.tsv"):groups[r["cluster"]].add(r["term"])
    want={frozenset("abcd"),frozenset("defg")}
    if set(map(frozenset,groups.values()))!=want:raise ValueError(groups)
    exact_out=args.output/"example-exact"
    call(args,"cluster",exact_out,opts)
    exact_members=table(exact_out/"clusters.tsv")
    if "".join(x["term"] for x in exact_members)!="abcefg":raise ValueError("Unexpected full-precision result")
    bridges=[r for r in table(out/"similarity.tsv") if "d" in (r["term1"],r["term2"])]
    if len(bridges)!=6 or any(not near(float(r["kappa"]),8/23) or float(r["comparison_kappa"])!=0.35 for r in bridges):
        raise ValueError("Incorrect published bridge rounding")
    return dict(source_sha256=digest(args.example),entities=len(patterns),features=len(features),
                positive_kappa_edges=len(table(out/"similarity.tsv")),groups=["abcd","defg"],
                group_membership_rows=8,shared_entity="d",unassigned_entity="h",
                bridge_edges=6,bridge_kappa=8/23,published_kappa=0.35,exact_groups=["abc","efg"])


def run(a):
    a.output.mkdir(parents=True,exist_ok=False)
    archives={}
    for i in (1,2):
        for name in ("functionalAnnotationChartReport","termClusterReport"):
            source=a.reports/(name+str(i)+".tab")
            archives[source.name]=archived(a,source)
    example=worked_example(a)
    return dict(jar_sha256=digest(a.jar),verifier_sha256=digest(Path(__file__)),
                integer_probability_and_reference_verifier_sha256=digest(Path(__file__).with_name("david_native_human.py")),
                archives=archives,fuzzy_worked_example=example)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("jar","reports","example","output","receipt"):p.add_argument("--"+k,required=True,type=Path)
    p.add_argument("--java",default="java")
    a=p.parse_args()
    result=run(a)
    with a.receipt.open("x",encoding="utf8",newline="\n") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
