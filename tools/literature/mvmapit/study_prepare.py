"""Restore P242's paired simulated PLINK and trait test case from the archived study software."""
import argparse
import csv
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import tarfile
import zipfile

ARCHIVE_SHA = "09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36"
SOFTWARE_SHA = "b0efbd0e7091e304e73eea1787732281dc57d3bb4ea447fb840fb93ce87386e8"
PREFIX = "jdstamp-sme-supplementary-38d6b5d/"
DATA = "sme/inst/testdata/"
FILES = ["test.bed","test.bim","test.fam","test.csv","allele_count_matrix.txt","test.cov","test_h2_0.5.pheno"]

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def sample_id(value):
    number=Decimal(value)
    if number!=number.to_integral_value():
        raise ValueError("Expected integral simulated participant identifier")
    return str(int(number))

def write_table(path,header,rows):
    with path.open("x",encoding="utf8",newline="") as out:
        writer=csv.writer(out,delimiter="\t",lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    with a.archive.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=ARCHIVE_SHA:
            raise ValueError("P242 DOI archive checksum mismatch")
    with zipfile.ZipFile(a.archive) as z:
        software=z.read(PREFIX+"sme_0.0.1.tar.gz")
    if sha(software)!=SOFTWARE_SHA:
        raise ValueError("Unexpected archived software bytes")
    with tarfile.open(fileobj=io.BytesIO(software),mode="r:gz") as t:
        raw={f:t.extractfile(DATA+f).read() for f in FILES}
        test=t.extractfile("sme/tests/testthat/test-mme.R").read()
    if not all(s in test for s in (b'"test.bed"',b'"test_h2_0.5.pheno"')):
        raise ValueError("Source test does not explicitly select the expected files")
    def fields(name):
        return [r.split() for r in raw[name].decode().splitlines()]
    fam=fields("test.fam")
    ids=[r[0] for r in fam]
    variants=[r[1] for r in fields("test.bim")]
    if (len(ids),len(set(ids)),len(variants),len(set(variants)))!=(200,200,100,100):
        raise ValueError("Unexpected variant/sample count or duplicate FID")
    cov=fields("test.cov")
    trait=fields("test_h2_0.5.pheno")
    if cov[0]!=["FID","IID","X1","X2","X3","X4"] or trait[0]!=["FID","IID","pheno"]:
        raise ValueError("Unexpected phenotype/covariate schema")
    if any([sample_id(r[0]) for r in table[1:]]!=ids for table in (cov,trait)):
        raise ValueError("Genotype/phenotype source FIDs or order differ")
    by_fid={sample_id(r[0]):r for r in trait[1:]}
    covars={sample_id(r[0]):r for r in cov[1:]}
    match_iids=sum(r[1]==sample_id(by_fid[r[0]][1]) for r in fam)
    if match_iids!=1 or {r[1] for r in fam}!={"1"} or not all(r[1]==covars[r[0]][1] for r in fam):
        raise ValueError("Unexpected phenotype/covariate composite identifier relationship")
    bed=raw["test.bed"]
    stride=(len(ids)+3)//4
    if bed[:3]!=bytes.fromhex("6c1b01") or len(bed)!=3+stride*len(variants):
        raise ValueError("Unexpected/incomplete SNP-major BED")
    genotypes=[]
    for j in range(len(variants)):
        packed=bed[3+j*stride:3+(j+1)*stride]
        genotypes.append([{0:2,2:1,3:0}[(packed[i//4]>>(2*(i%4)))&3] for i in range(len(ids))])
    transpose=tuple(zip(*genotypes))
    numeric=list(csv.reader(io.StringIO(raw["allele_count_matrix.txt"].decode())))
    csv_data=list(csv.reader(io.StringIO(raw["test.csv"].decode())))
    if csv_data[0]!=variants or any(tuple(tuple(map(int,r)) for r in table)!=transpose for table in (numeric,csv_data[1:])):
        raise ValueError("PLINK A1 dosages differ from the two published text exports")
    if not all(len(set(g))>1 for g in genotypes):
        raise ValueError("Expected all source markers to be polymorphic")
    a.out.mkdir(parents=True,exist_ok=False)
    write_table(a.out/"genotypes.tsv",["variant",*ids],([v,*g] for v,g in zip(variants,genotypes)))
    write_table(a.out/"phenotypes.tsv",["sample","trait","X1","X2","X3","X4"],([k,by_fid[k][2],*covars[k][2:]] for k in ids))
    (a.out/"variants.txt").write_text("\n".join(variants)+"\n",encoding="utf8",newline="\n")
    (a.out/"subset.txt").write_text("rs1\nrs2\nrs5\nrs25\nrs50\nrs100\n",encoding="utf8",newline="\n")
    receipt=dict(status="PASS",source_doi="10.5281/zenodo.15733563",archive_sha256=ARCHIVE_SHA,archived_sme_version="0.0.1",
                 archived_member=PREFIX+"sme_0.0.1.tar.gz",archived_member_sha256=SOFTWARE_SHA,
                 source_members={DATA+k:{"bytes":len(v),"sha256":sha(v)} for k,v in raw.items()},
                 paired_source_test_sha256=sha(test),samples=len(ids),genotyped_markers=len(variants),eligible_markers=len(variants),
                 unmatched_FIDs=0,phenotype_composite_ids_matching_FAM=match_iids,covariate_composite_ids_matching_FAM=len(ids),
                 allele1_calls_verified_against_two_text_exports=len(ids)*len(variants),
                 normalized_input_sha256={p.name:sha(p.read_bytes()) for p in sorted(a.out.iterdir())},
                 scope="Authors' simulated software test panel. The unique FIDs and row order agree across source files. A composite FID/IID join would match only the first phenotype row.")
    (a.out/"STUDY-INPUTS.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")

if __name__=="__main__":
    main()
