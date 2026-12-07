"""Verify original RareEffect's first-BIM record behavior with measured, aligned human genotypes."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

from study_apoc3 import genotypes, VCF


def read_bed(prefix,samples):
    fam=[s.split()[1] for s in prefix.with_suffix(".fam").read_text().splitlines()]
    assert fam==samples
    bed=prefix.with_suffix(".bed").read_bytes()
    assert bed[:3]==b"\x6c\x1b\x01"
    width=(len(fam)+3)//4
    rows={}
    for i,row in enumerate(prefix.with_suffix(".bim").read_text().splitlines()):
        _,marker,_,pos,alt,ref=row.split()
        assert marker=="11:"+pos+":"+ref+":"+alt
        chunk=bed[3+i*width:3+(i+1)*width]
        rows[marker]=[{0:2,2:1,3:0}[(chunk[k//4]>>(2*(k%4)))&3] for k in range(len(fam))]
    assert len(bed)==3+len(rows)*width
    return rows


def scores(path):
    with path.open() as f:
        return {r["IID"]:[float(r[k]) for k in ["PRS_lof","PRS_mis","PRS_syn","PRS"]]
                for r in csv.DictReader(f,delimiter="\t")}


def run(root,script,rscript):
    work=root/"apoc3"
    samples,records=genotypes(work/VCF)
    reference={m:[gt.count("1") for gt in g] for m,g in records}
    direct=read_bed(work/"apoc3",samples)
    before=next(iter(direct))
    assert all(reference[m]==g for m,g in direct.items())
    marker,gt=next((m,g) for m,g in records if int(m.split(":")[1])<int(before.split(":")[1]) and m not in direct)
    chrom,pos,ref,alt=marker.split(":")
    with (work/"study-rare.vcf").open() as original,(work/"order-control.vcf").open("w") as target:
        for line in original:
            target.write(line)
            if line.startswith("#CHROM"):
                target.write("\t".join([chrom,pos,marker,ref,alt,".","PASS",".","GT",*gt])+"\n")
    prefix=work/"order-control"
    subprocess.run(["plink2","--vcf",str(prefix.with_suffix(".vcf")),"--make-bed","--out",str(prefix)],
                   check=True,stdout=subprocess.DEVNULL)
    control=read_bed(prefix,samples)
    assert list(control)==[marker,*direct] and all(g==reference[m] for m,g in control.items())
    for bfile,out in [("apoc3","primary-oracle"),("order-control","control-oracle")]:
        b=work/bfile
        cmd=[rscript,"--vanilla",script,"--effectFile",work/"MarkerID-BETA.tsv",
             "--bedFile",b.with_suffix(".bed"),"--bimFile",b.with_suffix(".bim"),"--famFile",b.with_suffix(".fam"),
             "--groupFile",work/"groups.txt","--geneName","APOC3","--outputPrefix",work/out]
        with (work/(out+".log")).open("w") as log:
            subprocess.run(list(map(str,cmd)),stdout=log,stderr=subprocess.STDOUT,check=True)
    actual=scores(work/"primary-oracle_APOC3_score.txt")
    sentinel=scores(work/"control-oracle_APOC3_score.txt")
    expected=scores(work/"independent-scores.tsv")
    assert set(actual)==set(sentinel)==set(expected)==set(samples)
    columns=["PRS_lof","PRS_mis","PRS_syn","PRS"]
    def compare(x,y):
        return {c:{"affected":sum(abs(x[k][i]-y[k][i])>1e-13 for k in x),
                   "max_abs":max(abs(x[k][i]-y[k][i]) for k in x)} for i,c in enumerate(columns)}
    pri=compare(actual,expected)
    pad=compare(sentinel,expected)
    assert [v["affected"] for v in pri.values()]==[0,5,0,5] and all(v["affected"]==0 for v in pad.values())
    metadata=json.loads((root/"STUDY-APOC3.json").read_bytes())["included"]
    weights={r["variant"]:r for r in metadata}
    last_lof=[m for m in direct if weights[m]["annotation"]=="lof"][-1]
    replacement=list(direct)[list(direct).index(last_lof)+1]
    w=weights[before]["weight"]
    assert weights[before]["annotation"]=="missense"
    inferred=[round((actual[k][1]-expected[k][1])/w+direct[before][i]) for i,k in enumerate(samples)]
    assert inferred==direct[replacement] and sum(x!=y for x,y in zip(inferred,direct[before]))==5
    assert max(abs((actual[k][1]-expected[k][1])-w*(inferred[i]-direct[before][i])) for i,k in enumerate(samples))<1e-13
    res=dict(primary_bed_variant_count=len(direct),padded_bed_variant_count=len(control),samples=len(samples),
             measured_selected_genotypes_verified=len(samples)*len(direct),genotypes_verified_in_padded_panel=len(samples)*len(control),
             unscored_leading_variant=marker,first_selected_variant=before,prior_read_lof_variant=last_lof,
             next_sequential_bed_variant=replacement,prior_seq_alt_counts=[sum(direct[before]),sum(direct[replacement])],
             empirical_original_vector_matches_ninth_bed_variant=True,unmodified_R_vs_vcf=pri,padded_unmodified_R_vs_vcf=pad,
             original_nonzero_totals=sum(v[3]!=0 for v in actual.values()),expected_nonzero_totals=sum(v[3]!=0 for v in expected.values()),
             source="SAIGE v1.5.2 src/PLINK.cpp lines 194-207, 216, 221. Zero-based index 0 skips seeking before fread; the requested marker label is still returned.")
    (root/"STUDY-ORDER-CONTROL.json").write_text(json.dumps(res,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("--original-script",type=Path,required=True)
    p.add_argument("--rscript",type=Path,required=True)
    args=p.parse_args()
    run(args.root.resolve(),args.original_script.resolve(),args.rscript.absolute())
