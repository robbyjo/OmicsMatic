"""Independent source-JSON, VCF and native likelihood comparison on the measured HG002 positive assay."""
import csv
import json
from pathlib import Path
import subprocess as sp
import sys
from original_setup import save,sha
from original_compare import variants

def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def main(root,jar):
    g=root/"direct/HG002-seeking"
    src=json.loads((g/"genotypes.json").read_text());expected={k:v for k,v in variants(src).items() if v["VariantType"]=="SmallVariant"}
    raw={k:{} for k in expected};vcf_data={}
    for line in (g/"genotypes.vcf").read_text().splitlines():
        if line.startswith("#"):continue
        f=line.split("\t");id=next(x[6:] for x in f[7].split(";") if x.startswith("VARID="))
        if id in expected:vcf_data[id]=dict(zip(f[8].split(":"),f[9].split(":")))
    d=root/"native-small";d.mkdir(exist_ok=True)
    for ext in ["json","vcf"]:
        sp.run(["java","-jar",jar,"expansionhunter","review-genotypes","--"+ext,g/("genotypes."+ext),"--out",d/ext],check=True)
        for row in read(d/ext/"small-variants.tsv"):
            k=row["variant_id"];data=expected[k];got=(int(row["ref_reads"]),int(row["alt_reads"]));counts=tuple(map(int,vcf_data[k]["AD"].split(",")))
            assert got==counts==(data["CountOfRefReads"],data["CountOfAltReads"])
            assert data["Genotype"]==row["gt"]==vcf_data[k]["GT"];raw[k][ext]=True
    sp.run(["java","-jar",jar,"expansionhunter","small-genotype","--input",d/"json/small-variants.tsv","--out",d/"fit"],check=True)
    diffs=[];filters=[]
    for row in read(d/"fit/results.tsv"):
        k=row["variant_id"];v=expected[k];assert row["computed_gt"]==v["Genotype"]
        for axis,name in [("ref","Ref"),("alt","Alt")]:
            assert row[axis+"_status"]==row["original_"+axis+"_status"]==v["StatusOf"+name+"Allele"]
            original=float(v["LogLikelihood"+name+"AllelePresent"]);assert original==float(row["original_"+axis+"_log10_lr"])
            observed=float(row[axis+"_log10_lr"]);assert float(format(observed,".6g"))==original,(observed,original)
            diffs.append(abs(original-observed))
        filters.append(row["computed_filter"]);raw[k]["native"]=True
    assert all(set(x)=={"json","vcf","native"} for x in raw.values())
    save(root/"ORIGINAL-NATIVE-SMALL.json",dict(status="PASS",jar_sha256=sha(jar),source="HG002 2x250 GIAB NIST seeking profile",
         small_variants=len(expected),genotype_matches=len(expected),reference_and_alternate_status_matches=2*len(expected),
         reference_and_alternate_read_counts_checked_per_review=2*len(expected),json_and_vcf_reviews_match=True,
         log10_likelihood_ratio_checks=len(diffs),match_source_six_significant_digits=True,max_absolute_difference=max(diffs),
         filters={f:filters.count(f) for f in sorted(set(filters))},breakpoint_evidence="The original JSON omits separate left/right graph breakpoint-spanning counts."))
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
