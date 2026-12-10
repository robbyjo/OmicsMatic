"""Restore the paper's exact simulated test panel and verify diploid genotype cells and sample keys."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import tarfile
import zipfile

ARCHIVE="09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36"
PKG="b0efbd0e7091e304e73eea1787732281dc57d3bb4ea447fb840fb93ce87386e8"
FOCAL=(3,8,9,13,16,19,29,34,93,97)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    with a.archive.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=ARCHIVE:raise ValueError("Author archive checksum mismatch")
    with zipfile.ZipFile(a.archive) as z:
        member,=[n for n in z.namelist() if n.endswith("/sme_0.0.1.tar.gz")]
        raw=z.read(member)
    if hashlib.sha256(raw).hexdigest()!=PKG:raise ValueError("Historical SME source differs")
    source={};a.out.mkdir(parents=True,exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(raw)) as t:
        keep=["sme/inst/testdata/"+s for s in ("test.bed","test.bim","test.fam","test.csv","allele_count_matrix.txt","test.h5","test_ld.h5","test_h2_0.5.pheno")]
        for n in keep+["sme/tests/testthat/test-mme.R","sme/R/sme.R"]:
            payload=t.extractfile(n).read()
            dest=a.out/Path(n).name
            if dest.exists() and dest.read_bytes()!=payload:raise ValueError("Earlier extracted source differs: "+n)
            if not dest.exists():dest.write_bytes(payload)
            source[dest.name]=dict(member=n,bytes=len(payload),sha256=hashlib.sha256(payload).hexdigest())
    fam=[l.split() for l in (a.out/"test.fam").read_text().splitlines()]
    bim=[l.split() for l in (a.out/"test.bim").read_text().splitlines()]
    pheno=[l.split() for l in (a.out/"test_h2_0.5.pheno").read_text().splitlines()[1:]]
    if len(fam)!=len(pheno) or [int(f[0]) for f in fam]!=[int(float(p[0])) for p in pheno] or len({f[0] for f in fam})!=len(fam):
        raise ValueError("Historical unique FID or row order mismatch")
    flat=[r.split(",") for r in (a.out/"allele_count_matrix.txt").read_text().splitlines()]
    with (a.out/"test.csv").open() as f: table=list(csv.reader(f))
    ids=[x[1] for x in bim]
    bed=(a.out/"test.bed").read_bytes()
    stride=(len(fam)+3)//4
    if bed[:3]!=b"\x6c\x1b\x01" or len(bed)!=3+stride*len(bim):raise ValueError("Original BED layout differs")
    source_table=table[1:]
    if len(source_table)!=len(fam) or table[0][-len(ids):]!=ids:raise ValueError("Transposed CSV source order differs")
    for j in range(len(bim)):
        for i in range(len(fam)):
            code=bed[3+j*stride+i//4]>>(2*(i%4))&3
            allele1={0:2,2:1,3:0}[code]
            if allele1!=int(flat[i][j]) or allele1!=int(source_table[i][-len(ids)+j]):
                raise ValueError("Source genotype count mismatch")
    for n,ix in {"focals.txt":FOCAL,"one.txt":[3],"all.txt":range(1,len(ids)+1)}.items():
        dest=a.out/n
        text="".join(ids[i-1]+"\n" for i in ix)
        if dest.exists() and dest.read_text()!=text:raise ValueError("Existing focal list differs")
        if not dest.exists():dest.write_text(text)
    report=dict(status="PASS",release_sha256=ARCHIVE,archived_source_package_sha256=PKG,source_files=source,
                genotype_cells_compared=len(fam)*len(bim),subjects=len(fam),variants=len(bim),fid_matches=len(fam),
                fid_iid_matches=sum((int(x[0]),int(x[1]))==(int(float(y[0])),int(float(y[1]))) for x,y in zip(fam,pheno)),
                focal_source_indices=list(FOCAL),source_case_count=5)
    (a.out/"STUDY-SIMULATION-PANEL.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    main()
