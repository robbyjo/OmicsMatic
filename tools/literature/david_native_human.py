"""Prepare a complete current human GO-BP reference and compare packaged DAVID results with integer counting."""
from argparse import ArgumentParser
from collections import defaultdict
import csv
from fractions import Fraction
import gzip
import hashlib
import json
from math import comb, expm1, isclose, log1p, log10
from pathlib import Path
import sqlite3
import subprocess


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def write_lines(path, items):
    with path.open("x",encoding="utf8",newline="\n") as f:
        for item in items:
            f.write(str(item)+"\n")


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f,delimiter="\t",quoting=csv.QUOTE_NONE))


def prepare(a):
    d=a.output
    d.mkdir(parents=True,exist_ok=False)
    db=sqlite3.connect(a.sqlite.resolve().as_uri()+"?mode=ro",uri=True)
    symbols=a.symbols.read_text(encoding="utf8").splitlines()
    if len(set(symbols))!=len(symbols) or len(symbols)!=666:
        raise ValueError("Expected all 666 published P098 Table 5 symbols, one per line")
    symbol_ids=defaultdict(list)
    for sym,gene in db.execute("SELECT i.symbol,g.gene_id FROM genes g JOIN gene_info i ON g._id=i._id ORDER BY i.symbol,g.gene_id"):
        symbol_ids[sym].append(gene)
    mapped={g:symbol_ids[g][0] for g in symbols if len(symbol_ids[g])==1}
    universe=[row[0] for row in db.execute("SELECT gene_id FROM genes ORDER BY gene_id")]
    write_lines(d/"background.txt",universe)
    write_lines(d/"genes.txt",sorted(set(mapped.values())))
    write_lines(d/"mapping.tsv",["submitted_symbol\tmatching_entrez_ids\tstatus"]+
                [s+"\t"+",".join(symbol_ids[s])+"\t"+("mapped" if s in mapped else "ambiguous" if symbol_ids[s] else "unrecognized")
                 for s in symbols])
    count=0
    with (d/"annotations.tsv.gz").open("xb") as target, gzip.GzipFile(fileobj=target,filename="",mode="wb",mtime=0) as z:
        z.write(b"category\tterm\tgene\n")
        for term,g in db.execute("SELECT DISTINCT b.go_id,g.gene_id FROM go_bp b JOIN genes g ON b._id=g._id ORDER BY b.go_id,g.gene_id"):
            z.write(f"GO_BP_DIRECT\t{term}\t{g}\n".encode())
            count+=1
    metadata=dict(db.execute("select name,value from metadata"))
    db.close()
    info=dict(annotation_sqlite_sha256=digest(a.sqlite), sqlite_name=a.sqlite.name,
              source_symbol_sha256=digest(a.symbols), symbol_source="P098 Supplementary Table 5, column A, rows 4–669",
              gene_namespace="NCBI Gene IDs; unique exact gene_info.symbol matches only", submitted=len(symbols),
              mapped_symbols=len(mapped), ambiguous_symbols=sum(len(symbol_ids[s])>1 for s in symbols),
              unrecognized_symbols=sum(not symbol_ids[s] for s in symbols), mapped_unique_ids=len(set(mapped.values())),
              GO_category="GO_BP_DIRECT, any evidence, no ancestor propagation", annotation_pairs=count,
              background_genes=len(universe), database_metadata=metadata, release=a.release,
              files={p.name:digest(p) for p in sorted(d.iterdir())})
    (d/"reference.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf8")


def exact(n, k, draws, start):
    """Return the exact rational tail and point mass, each finally rounded to a float."""
    peak=min(k,draws)
    if not max(0,k+draws-n)<=start<=peak:
        raise ValueError((n,k,draws,start))
    denominator=comb(n,draws)
    mass=comb(k,start)*comb(n-k,draws-start)
    total=mass
    next_weight=mass
    for j in range(start,peak):
        next_weight=next_weight*(k-j)*(draws-j)//((j+1)*(n-k-draws+j+1))
        total+=next_weight
    return total/denominator, mass/denominator


def adjustment(p):
    idx=sorted(range(len(p)),key=p.__getitem__,reverse=True)
    best=1
    out=[0]*len(p)
    for i,key in enumerate(idx):
        best=min(best,p[key]*len(p)/(len(p)-i))
        out[key]=best
    return out


def call(a, op, dest, *extra):
    opts=["--genes",a.reference/"genes.txt","--background",a.reference/"background.txt",
          "--annotations",a.reference/"annotations.tsv.gz"]
    subprocess.run([a.java,"-Xmx3g","-jar",a.jar,"david",op,*opts,*extra,"--out",dest,"--no-config","--no-log"],
                   check=True,capture_output=True)


def near(actual,expected):
    return isclose(actual,expected,rel_tol=2e-10,abs_tol=1e-310)


def compare(a):
    a.output.mkdir(parents=True,exist_ok=False)
    ref=json.loads((a.reference/"reference.json").read_bytes())
    if not all(digest(a.reference/n)==h for n,h in ref["files"].items()):
        raise ValueError("Human input identity differs from reference")
    gene_ids=set((a.reference/"genes.txt").read_text().splitlines())
    annotations=defaultdict(set)
    with gzip.open(a.reference/"annotations.tsv.gz","rt") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            annotations[row["term"]].add(row["gene"])
    annotated=set().union(*annotations.values())
    pop_total=len(annotated)
    selected=gene_ids & annotated
    list_total=len(selected)
    hits={k:v & selected for k,v in annotations.items() if not v.isdisjoint(selected)}
    call(a,"chart",a.output/"chart","--min-count","1","--max-ease","1")
    result=table(a.output/"chart/chart.tsv")
    if set(r["term"] for r in result)!=hits.keys() or len(result)!=len(hits):
        raise ValueError("Term universe differs")
    expected=[]
    maxima=defaultdict(float)
    for r in result:
        term=r["term"]
        counts=len(hits[term]),list_total,len(annotations[term]),pop_total
        if tuple(int(r[k]) for k in ("count","list_total","pop_hits","pop_total"))!=counts:
            raise ValueError("Margins differ: "+term)
        x,lt,k,n=counts
        fisher=exact(n,k,lt,x)[0]
        ease,mass=exact(n,k,lt-1,x-1)
        if x<=1:ease=1.0
        expected.append(ease)
        measures=dict(ease_p=ease,jackknife_mass_p=mass,fisher_p=fisher,
                      percent=100*x/len(gene_ids),fold_enrichment=x/lt/(k/n))
        for label,v in measures.items():
            obs=float(r[label])
            if not near(obs,v):raise ValueError((term,label,obs,v))
            maxima[label]=max(maxima[label],abs(obs-v))
    for r,b,p in zip(result,adjustment(expected),expected,strict=True):
        for name,val in (("benjamini",b),("bonferroni_sidak",-expm1(len(result)*log1p(-p)) if p<1 else 1)):
            obs=float(r[name])
            if not near(obs,val):raise ValueError((r["term"],name,obs,val))
            maxima[name]=max(maxima[name],abs(obs-val))
    membership=table(a.output/"chart/genes.tsv")
    truth={(k,g) for k,genes in hits.items() for g in genes}
    if len(membership)!=len(truth) or {(r["term"],r["gene"]) for r in membership}!=truth:
        raise ValueError("Participating-gene rows differ")
    call(a,"cluster",a.output/"cluster","--min-count","3","--max-ease","0.01")
    eligible={r["term"]:float(r["ease_p"]) for r in result if int(r["count"])>=3 and float(r["ease_p"])<=0.01}
    term_ids=sorted(eligible)
    qualified={}
    for i,t in enumerate(term_ids):
        for u in term_ids[i+1:]:
            both=len(hits[t]&hits[u])
            if both<3:continue
            a1=len(hits[t]);b1=len(hits[u]);n=len(gene_ids)
            observed=Fraction(both+n-a1-b1+both,n)
            chance=Fraction(a1*b1+(n-a1)*(n-b1),n**2)
            if chance<1:
                k=(observed-chance)/(1-chance)
                if k>=Fraction(1,2):qualified[t,u]=(both,float(k))
    edges=table(a.output/"cluster/similarity.tsv")
    if len(qualified)!=len(edges):raise ValueError("Kappa edge count differs")
    for r in edges:
        count,k=qualified[r["term1"],r["term2"]]
        if int(r["shared_genes"])!=count or not near(float(r["kappa"]),k):
            raise ValueError("Kappa edge differs")
    groups=defaultdict(list)
    for r in table(a.output/"cluster/clusters.tsv"):groups[r["cluster"]].append(r)
    for group in groups.values():
        score=-sum(log10(eligible[r["term"]]) for r in group)/len(group)
        if any(not near(float(r["enrichment_score"]),score) for r in group):
            raise ValueError("Group enrichment score differs")
    return dict(jar_sha256=digest(a.jar),verifier_sha256=digest(Path(__file__)),reference=ref,
                tested_terms=len(result),category_annotated_background=pop_total,category_annotated_query=list_total,
                verified_gene_memberships=len(truth),statistic_absolute_errors=dict(maxima),
                cluster_chart_terms=len(eligible),unique_kappa_comparisons=len(term_ids)*(len(term_ids)-1)//2,
                passing_kappa_edges=len(edges),groups=len(groups),group_membership_rows=sum(map(len,groups.values())),
                archived_historical_run=False,scope="Contemporary reference sensitivity with exact P098 submitted symbols; original 6.8 mappings and clustering are unavailable.")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    subs=p.add_subparsers(dest="action",required=True)
    prep=subs.add_parser("prepare")
    for option in ("sqlite","symbols","output"):prep.add_argument("--"+option,type=Path,required=True)
    prep.add_argument("--release",required=True)
    fit=subs.add_parser("compare")
    for option in ("jar","reference","output","receipt"):fit.add_argument("--"+option,type=Path,required=True)
    fit.add_argument("--java",default="java")
    a=p.parse_args()
    if a.action=="prepare":prepare(a)
    else:
        result=compare(a)
        with a.receipt.open("x",encoding="utf8") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
