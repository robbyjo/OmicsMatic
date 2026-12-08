"""Verify Java's source precision, exact ordered allele keys, missingness and reference-allele control."""
import collections,csv,gzip,hashlib,json,struct,subprocess,sys
from pathlib import Path
root,jar=map(lambda p:Path(p).resolve(),sys.argv[1:3])
work=root/"packaged"/sys.argv[3];work.mkdir(parents=True,exist_ok=True)
data=root/"data"
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
assert sha(jar)==sys.argv[4]
def rows(file):
    with file.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def scores(s):
    with gzip.open(data/(s+".tsv.gz"),"rt") as f:
        next(f)
        return {tuple(a[:4]):float(a[4]) for l in f if (a:=l.rstrip().split("\t"))}
def key(r):return tuple(r[k] for k in ("chrom","pos","ref","alt"))
def run(case,input_file,build,model,flags):
    out=work/case
    if not (out/"annotations.tsv").exists():
        cmd=["java","-Xmx3g","-jar",jar,"bayesdel","annotate","--input",input_file,"--build",build,"--model",model,"--out",out,*flags]
        p=subprocess.run(list(map(str,cmd)),text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (work/(case+".log")).write_text(p.stdout)
        assert p.returncode==0,(case,p.returncode,p.stdout)
    return rows(out/"annotations.tsv")
a,n,n9,n38=[scores(s) for s in ("GRCh37-addAF","GRCh37-noAF","GRCh37-chr9-noAF","GRCh38-noAF")]
q9=work/"chr9-queries.tsv";q9.write_text("chrom\tpos\tref\talt\n"+"".join("\t".join(k)+"\n" for k in n9))
track=["--tracks",data/"tracks","--reference",data/"GRCh37.fa"]
b37="GRCh37";b38="GRCh38"
cases=[
("chr13-author",data/"queries.tsv",b37,"both",["--add-af",data/"GRCh37-addAF.tsv.gz","--no-af",data/"GRCh37-noAF.tsv.gz"],{"addAF":a,"noAF":n},False),
("chr13-bigwig",data/"queries.tsv",b37,"both",track,{"addAF":a,"noAF":n},True),
("chr9-author",q9,b37,"noAF",["--no-af",data/"GRCh37-chr9-noAF.tsv.gz"],{"noAF":n9},False),
("chr9-bigwig",q9,b37,"noAF",track,{"noAF":n9},True),
("chr13-author-grch38",data/"queries-grch38.tsv",b38,"noAF",["--no-af",data/"GRCh38-noAF.tsv.gz"],{"noAF":n38},False)]
report=[]
for case,q,build,model,flags,expected,fp32 in cases:
    actual=run(case,q,build,model,flags)
    assert [key(r) for r in actual]==list(next(iter(expected.values())))
    for row in actual:
        for field,truth in expected.items():
            v=truth[key(row)]
            if fp32:v=struct.unpack("f",struct.pack("f",v))[0]
            assert row[field+"_status"]=="scored" and float(row[field])==v,(case,key(row),row[field],v)
    report.append(dict(case=case,rows=len(actual),matched_values=len(actual)*len(expected),max_source_precision_error=0))
    print("PASS",case,flush=True)
study=rows(root/"P103/author-comparison.tsv")
actual=run("P103-all",root/"P103/study-alleles.tsv",b37,"noAF",["--no-af",root/"P103/BayesDel_170824_noAF.GRCh37.gz"])
assert [key(r) for r in actual]==[key(r) for r in study]
status=collections.Counter();differences=[]
for r,h in zip(actual,study):
    status[r["noAF_status"]]+=1
    if h["author_score"]:
        assert r["noAF_status"]=="scored" and float(r["noAF"])==float(h["author_score"])
        if h["study_scores"]:differences.extend(abs(float(x)-float(r["noAF"])) for x in h["study_scores"].split(";") if x not in ("",".","NA","nan"))
    else:assert r["noAF"]=="NA" and r["noAF_status"]!="scored"
assert len(differences)==24630 and max(differences)<1e-12
report.append(dict(case="P103-all",rows=len(actual),matched_values=status["scored"],status_counts=status,
    matched_historical_study_scores=len(differences),max_published_error=max(differences),max_source_precision_error=0))
control=work/"controls.vcf"
control.write_text("##fileformat=VCFv4.2\n##reference=GRCh37\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "13\t19748003\tmulti\tT\tA,C,G\t.\tPASS\t.\n13\t19748003\trefchannel\tT\tT\t.\tPASS\t.\n"
    "13\t19748003\twrongref\tC\tA\t.\tPASS\t.\n13\t19748003\tins\tT\tTA\t.\tPASS\t.\n13\t19748003\trepeat\tT\tA\t.\tPASS\t.\n")
z=run("controls",control,b37,"both",track)
states=["scored","scored","scored","ref_equals_alt","ref_mismatch","unsupported_allele","scored"]
assert [r["noAF_status"] for r in z]==states and [r["addAF_status"] for r in z]==states
assert [r["alt_index"] for r in z[:3]]==["1","2","3"]
assert all(z[0][s]==z[-1][s] for s in ("noAF","addAF"))
assert all(r["addAF"]==r["noAF"]=="NA" for r in z[3:6]) and (work/"controls"/"WARNINGS.md").exists()
report=dict(status="PASS",packaged_jar_sha256=sha(jar),profiles=report,scientific_values=sum(a["matched_values"] for a in report),
    control=dict(states=states,multiallelic_alt_indices=[1,2,3],warnings_present=True))
(root/"ORIGINAL-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")
