"""Replay the two published Japanese lead associations, including the HLA-region insertion."""
import argparse
import csv
from pathlib import Path
import subprocess

from study_compare import equal
from study_genomewide import REFERENCE, SSF, dump
from study_leads import JAPANESE, japanese_rows


def prepare(refs,out):
    out.mkdir(mode=0o700)
    inputs=japanese_rows(refs)
    vc=refs/REFERENCE
    with (out/"japanese-leads.tsv").open("x") as t, (out/"japanese-leads.vcf").open("x") as v:
        w=csv.DictWriter(t,delimiter="\t",fieldnames=SSF,lineterminator="\n")
        w.writeheader()
        v.write(subprocess.check_output(["tabix","-H",vc],text=True))
        for rs,datum in inputs.items():
            ch,p=JAPANESE[rs]["pos"]
            lines=subprocess.check_output(["tabix",vc,f"{ch}:{p}-{p}"],text=True).splitlines()
            hits=[]
            for line in lines:
                chrom,pos,_,ref,alt,*_=line.split("\t")
                if (int(chrom),int(pos))==(ch,p) and ref==datum["NEA"] and alt==datum["EA"]:
                    hits.append(line)
            if len(hits)!=1:
                raise ValueError("Expected one exact published REF/ALT for "+rs)
            for line in lines:v.write(line+"\n")
            w.writerow(dict(zip(SSF,(ch,p,datum["EA"],datum["NEA"],datum["BETA"],datum["OR"],datum["Z"],
                         datum["SE"],datum["P"],datum["EAF"],datum["SNP"],"Japanese",rs))))
    with (out/"japanese-leads.vcf.gz").open("xb") as raw:
        subprocess.run(["bgzip","-c",out/"japanese-leads.vcf"],stdout=raw,check=True)
    subprocess.run(["tabix","-p","vcf",out/"japanese-leads.vcf.gz"],check=True)


def check(panel,native,original):
    def table(path):
        with path.open() as f:return {r["source_row"]:r for r in csv.DictReader(f,delimiter="\t")}
    raw=table(panel/"japanese-leads.tsv")
    a=table(native/"harmonised.tsv")
    b=table(original/"harmonised.tsv")
    if not set(a)==set(b)==set(raw)==set(JAPANESE):raise ValueError("Japanese lead identities changed")
    results={}
    for rs in JAPANESE:
        r=raw[rs]
        code="10" if rs=="rs80079921" else "5"
        expected={**r,"hm_code":code,"rsid":"."}
        issues=[]
        for key,value in expected.items():
            if not all(equal(key,x[key],value) for x in (a[rs],b[rs])):issues.append(key)
        results[rs]=dict(chromosome=int(r["chromosome"]),hg19_position=int(r["base_pair_location"]),
            exact_reference_ref=r["other_allele"],exact_reference_alt=r["effect_allele"],reference_rsid=None,
            native_code=a[rs]["hm_code"],original_code=b[rs]["hm_code"],expected_code=code,
            published_effect_allele=r["effect_allele"],beta=float(r["beta"]),odds_ratio=float(r["odds_ratio"]),
            z_score=float(r["z_score"]),standard_error=float(r["standard_error"]),p_value=float(r["p_value"]),
            effect_allele_frequency=float(r["effect_allele_frequency"]),checked_fields=len(expected),discrepancies=issues)
    return results


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path)
    p.add_argument("--panel",required=True,type=Path)
    p.add_argument("--prepare",action="store_true")
    p.add_argument("--native",type=Path)
    p.add_argument("--original",type=Path)
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.prepare:prepare(a.refs,a.panel)
    else:
        values=check(a.panel,a.native,a.original)
        success=all(not r["discrepancies"] for r in values.values())
        dump(a.out,dict(status="PASS" if success else "DIFFERENCES",groups=values,
             scope="Exact hg19-position GRCh37 Phase 3 REF/ALT matches used as published. The two reference IDs are missing. Table 1 supplies the published rsIDs. The insertion is outside the biallelic single-base genome-wide consensus denominator."))
        if not success:raise SystemExit("Japanese lead discrepancies")
