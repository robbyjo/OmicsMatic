"""Compare popscle v0.1-beta CLI results, known pool truth and the authors' public full-read calls."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess as sp
from popscle_fixture import construct

def rows(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt") as f:return list(csv.reader(f,delimiter="\t"))

def compare(jar,home,study,out):
    out.mkdir(); p=home/"popscle"; cells,donors=construct(out/"fixture"); f=out/"fixture"
    base=["java","-jar",jar,"popscle"]; report={"methods":{},"controls":{}}
    def run(args,log,code=0):
        with (out/log).open("w") as logf:
            rc=sp.run(list(map(str,args)),cwd=out,stdout=logf,stderr=sp.STDOUT).returncode
        if rc!=code:raise ValueError(f"{log} expected {code} got {rc}: "+(out/log).read_text()[-700:])
    def bundle(name,method,args,code=0):
        dest=out/("package-"+name)
        run([*base,"--home",home,"--method",method,*args,"--out",dest],name+".package.log",code)
        return dest
    def direct(name,method,args):
        pre=out/("direct-"+name)
        run([p,method,*args,"--out",pre],name+".direct.log")
        return pre
    def match_file(a,b):
        x=rows(a);y=rows(b)
        assert x==y,(str(a),len(x),len(y))
        return len(x)-1
    def pile(name,bam,variants,bc,mq):
        args=["--bam",bam,"--sites",variants,"--min-mq",mq]
        upstream=["--sam",bam,"--vcf",variants,"--min-MQ",mq,"--skip-umi"]
        if bc:args.extend(["--barcodes",bc]);upstream.extend(["--group-list",bc])
        pack=bundle(name,"pileup",args)/"results"/"pileup";ref=direct(name,"dsc-pileup",upstream)
        sizes={k:match_file(Path(str(pack)+k),Path(str(ref)+k)) for k in [".var.gz",".cel.gz",".plp.gz"]}
        report["methods"][name]=dict(operation="dsc-pileup",exact_direct_tables=True,counts=sizes)
        return pack,ref
    def assignment(name,method,args,upstream):
        pack=bundle(name,method,args)/"results";ref=direct(name,method,upstream)
        ext=".best" if method=="demuxlet" else ".clust1.samples.gz"
        n=match_file(pack/("calls"+ext),Path(str(ref)+ext))
        matrix=rows(Path(str(ref)+ext)); calls=[dict(zip(matrix[0],r,strict=True)) for r in matrix[1:]]
        expected=[["barcode","donor_or_cluster"]]+[[r["BARCODE"],r["SNG.BEST.GUESS"]] for r in calls if r["DROPLET.TYPE"]=="SNG"]
        assert rows(pack/"singlets.tsv")==expected
        record=dict(operation=method,rows=n,exact_direct_tables=True,native_singlets_equal=True,
                    classes=dict(Counter(r["DROPLET.TYPE"] for r in calls)))
        if method=="freemuxlet":
            v=rows(pack/"calls.clust1.vcf.gz");d=rows(Path(str(ref)+".clust1.vcf.gz"))
            a=[r for r in v if not r[0].startswith("##")];b=[r for r in d if not r[0].startswith("##")]
            assert a==b and len(a)>1
            record["cluster_genotype_rows"]=len(a)-1
        report["methods"][name]=record
        return {r["BARCODE"]:r for r in calls}
    def verify_truth(calls,free):
        mapping={i:calls[f"S{i}-0"]["SNG.BEST.GUESS"] if free else donors[i] for i in range(3)}
        assert len(set(mapping.values()))==3
        for b,grp in cells[:27]:
            r=calls[b]
            if len(grp)==1:assert r["DROPLET.TYPE"]=="SNG" and r["SNG.BEST.GUESS"]==mapping[grp[0]],b
            else:assert r["DROPLET.TYPE"]=="DBL" and set(r["BEST.GUESS"].split(",")[:2])=={mapping[i] for i in grp},b
        assert calls["sparse"]["DROPLET.TYPE"]=="AMB"
    bam=study/"panel.bam";v=study/"panel.vcf.gz";sites=study/"panel.sites.vcf.gz";bc=study/"panel.barcodes.tsv"
    known=assignment("blood-reference","demuxlet",["--bam",bam,"--genotypes",v,"--profile","P192","--field","GP","--barcodes",bc],
                       ["--sam",bam,"--vcf",v,"--field","GP","--min-MQ",30,"--group-list",bc])
    original=dict(rows(study/"panel.original.tsv")[1:])
    singlets={k:r for k,r in known.items() if r["DROPLET.TYPE"]=="SNG"}
    pairs=Counter((r["DROPLET.TYPE"],original[k].split("-")[0]) for k,r in known.items())
    report["controls"]["published_full_data_comparison"]=dict(prespecified_barcodes=len(original),reported=len(known),missing=len(original)-len(known),
        slice_singlets=len(singlets),same_named_full_data_singlets=sum(original[k]=="SNG-"+r["SNG.BEST.GUESS"] for k,r in singlets.items()),
        classification_cross_tab={a+"/"+b:n for (a,b),n in sorted(pairs.items())})
    pp,dp=pile("blood-pileup",bam,sites,bc,30)
    assignment("blood-pileup-reference","demuxlet",["--pileup",pp,"--genotypes",v,"--profile","P192","--field","GP"],
               ["--plp",dp,"--vcf",v,"--field","GP"])
    assignment("blood-free","freemuxlet",["--pileup",pp,"--n-donors",4,"--seed",19],["--plp",dp,"--nsample",4,"--seed",19])
    v=f/"gt.vcf.gz";bam=f/"reads.bam"
    liver=assignment("liver-settings","demuxlet",["--profile","P187","--bam",bam,"--genotypes",v,"--sample-list",f/"candidates.tsv","--rna-umis",f/"rna.tsv"],
        ["--sam",bam,"--vcf",v,"--group-list",f/"selected.tsv","--sm-list",f/"candidates.tsv","--field","GT","--min-BQ",20,"--min-MQ",30,"--min-mac",4,"--min-callrate",0.95])
    verify_truth(liver,False)
    assert all(k not in liver for k in ("below","low-mq","low-bq")) and liver["S0-0"]["NUM.SNPS"]=="100"
    complete=f/"complete.vcf.gz"
    sp.run(["bcftools","view","--no-version","-i","F_MISSING=0","-Oz","-o",complete,v],check=True)
    sp.run(["tabix","-p","vcf",complete],check=True)
    eight=f/"eight-donors.tsv"
    eight.write_text("".join(donors[i]+"\n" for i in (0,1,2,7,15,19,30,38)))
    for field,reference in [("GP",complete),("PL",v)]:
        calls=assignment("pooled-"+field,"demuxlet",["--profile","P192","--field",field,"--bam",bam,"--genotypes",reference,"--sample-list",eight],
                         ["--sam",bam,"--vcf",reference,"--field",field,"--min-MQ",30,"--sm-list",eight])
        verify_truth(calls,False)
        assert "low-bq" in calls and "low-mq" not in calls
    spack,sdirect=pile("planted-pileup",bam,v,None,20)
    free=assignment("known-free","freemuxlet",["--bam",bam,"--sites",v,"--n-donors",3,"--seed",19],
                    ["--plp",sdirect,"--nsample",3,"--seed",19])
    verify_truth(free,True)
    for ext in (".cel.gz",".plp.gz",".var.gz"):
        match_file(out/"package-known-free"/"results"/("pileup"+ext),Path(str(sdirect)+ext))
    report["controls"]["known_mixtures"]=dict(true_singlets=24,true_doublets=3,true_ambiguous=1,all_named_donors_and_pairs_correct=True,
        free_clusters_checked_up_to_label_permutation=True,p187_umi_boundary_and_bq_mq_mac_callrate_checked=True)
    broken=bundle("missing-GP","demuxlet",["--profile","P192","--field","GP","--bam",bam,"--genotypes",v],2)
    raw=direct("missing-GP","demuxlet",["--sam",bam,"--vcf",v,"--field","GP","--min-MQ",30])
    bad_table=Path(str(raw)+".best")
    assert match_file(broken/"invalid-calls.best",bad_table)==30 and not (broken/"results").exists()
    assert "Unusable likelihood" in (broken/"WARNINGS.md").read_text()
    table=rows(bad_table);i=table[0].index("SNG.POSTERIOR")
    report["controls"]["missing_GP"]=dict(upstream_exit=0,packaged_exit=2,nonfinite_singlet_posteriors=sum(r[i].lower() in ("nan","-nan") for r in table[1:]),diagnostics_match_upstream=True)
    wrong=bundle("wrong-mq","demuxlet",["--profile","P192","--pileup",spack,"--genotypes",v],2)
    missing=out/"no-runtime"
    run([*base,"--method","demuxlet","--home",out/"absent","--out",missing],"unavailable.log",3)
    for folder in (wrong,missing):assert (folder/"WARNINGS.md").exists() and not (folder/"results").exists()
    report["controls"]["incompatible_pileup_and_absent_runtime"]=[2,3]
    report["jar_sha256"]=hashlib.file_digest(jar.open("rb"),"sha256").hexdigest()
    report["binary_sha256"]=hashlib.file_digest(p.open("rb"),"sha256").hexdigest()
    return report

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","home","study","out"):parser.add_argument(k,type=Path)
    a=parser.parse_args();print(json.dumps(compare(*(p.resolve() for p in (a.jar,a.home,a.study,a.out))),indent=2))
