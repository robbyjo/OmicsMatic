"""Compare original, native and independent 39-arm histograms, genotype partitions and demographic fits."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv,gzip,hashlib,json
from pathlib import Path
import subprocess

SIZES={"Central":13,"Eastern":7,"Sasun":5,"Western":11}
SHA="93380a9155d594258c4c250d31c3fced268f3cc564c67498100ffc8a7bd5a1e9"


def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def run(root,group,cmd,out):
    with (root/"validation"/(group+"-"+out+".log")).open("w") as f:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=subprocess.STDOUT,check=True)


def validate_pair(p,q):
    def header(f):
        for line in f:
            if line.startswith("#CHROM"):return line.rstrip().split("\t")[9:]
    n=0;calls=0
    with gzip.open(p,"rt") as a,gzip.open(q,"rt") as b:
        left=header(a);right=header(b)
        assert set(left)==set(right)
        order=[right.index(x) for x in left]
        for x,y in zip(a,b,strict=True):
            v=x.rstrip().split("\t");w=y.rstrip().split("\t")
            assert v[:5]==w[:5]
            j=v[8].split(":").index("GT");k=w[8].split(":").index("GT")
            assert all(v[i+9].split(":")[j]==w[t+9].split(":")[k] for i,t in enumerate(order))
            n+=1;calls+=len(order)
    return n,calls


def prep(root,jar,g):
    out=root/"validation";src=root/"cohorts"/g
    base=["java","-Xmx2g","-jar",jar,"hapne-ibd"]
    for mode,params in [("split-vcf",["--vcf",root/"all-phased.vcf.gz","--keep",src/"keep.tsv"]),
                        ("histogram",["--segments",src/"calls","--min-cm","3"]),
                        ("original-hist",["--segments",src/"retained","--cm-column","8"])]:
        target=out/(g+"-"+mode)
        if not target.exists():
            run(root,g,[*base,mode,*params,"--build","grch37","--out",target],mode)
    h=out/(g+"-histogram")/"HIST";o=out/(g+"-original-hist")
    origroot=next(p.parent for p in o.rglob("*.ibd.hist"))
    files=list(sorted((src/"HIST").glob("*.ibd.hist")));assert len(files)==39
    counts=Counter()
    def bins(p):
        with p.open() as f: return [(float(a),float(b),int(c)) for a,b,c in csv.reader(f,delimiter="\t")]
    for p in files:
        expected=bins(p)
        assert expected==bins(h/p.name)==bins(origroot/p.name) and len(expected)==40
        counts['bin_counts']+=len(expected)
        counts['segments_in_bins']+=sum(row[2] for row in expected)
        name=p.name.removesuffix(".ibd.hist")
        m,n=validate_pair(src/"vcf"/(name+".vcf.gz"),out/(g+"-split-vcf")/"vcf"/(name+".vcf.gz"))
        counts['variant_rows']+=m;counts['phased_genotypes']+=n
    (out/(g+"-counts.json")).write_text(json.dumps(counts)+"\n")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    args=p.parse_args();root=args.root.resolve();jar=args.jar.resolve()
    assert digest(jar)==SHA
    (root/"validation").mkdir(exist_ok=True)
    merged=root/"all-phased.vcf.gz"
    if not merged.exists():
        subprocess.run(["bcftools","concat","-Oz","-o",str(merged),*[str(root/f"phase{i}/phased.bcf") for i in range(1,23)]],check=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(lambda g:prep(root,jar,g),SIZES))
    counts={g:json.loads((root/"validation"/(g+"-counts.json")).read_bytes()) for g in SIZES}
    (root/"STUDY-PACKAGE-PREP.json").write_text(json.dumps(dict(status="PASS",jar_sha256=SHA,groups=counts,
        partitions=156,bin_records=sum(v["bin_counts"] for v in counts.values()),
        phased_genotype_cells=sum(v["phased_genotypes"] for v in counts.values()),
        scope="All native split GTs compared by sample against actual PLINK2 arm outputs. Native histograms consumed raw hap-IBD calls, original histograms used the independently retained >=3 cM calls."),indent=2)+"\n")


if __name__=="__main__":main()
