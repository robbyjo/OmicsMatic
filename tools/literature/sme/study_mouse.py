"""Prepare a complete-case chr19 panel for the public measured HS mouse MCV residual."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import tarfile
import zipfile

STEM = "./HSmice/1_QTL_data/HSmice."
EXTS = ("bed", "bim", "cols", "fam", "phe")
ARCHIVE = "dd6fb1912e4b4a87e8bb35606f8b9fb9492df2276985eda8f888d20af240cae8"

def sha(data):
    return hashlib.sha256(data).hexdigest()

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, help="Full original HSmice.tar.gz")
    ap.add_argument("--bundle", type=Path, required=True, help="Create or read the five-member public source ZIP")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    if a.archive:
        with a.archive.open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != ARCHIVE:
                raise ValueError("Original archive SHA-256 mismatch")
        with tarfile.open(a.archive) as t, zipfile.ZipFile(a.bundle, "x") as z:
            for ext in EXTS:
                data = t.extractfile(STEM + ext).read()
                entry = zipfile.ZipInfo("HSmice." + ext, date_time=(1980,1,1,0,0,0))
                entry.compress_type = zipfile.ZIP_DEFLATED
                z.writestr(entry, data, compresslevel=6)
    with zipfile.ZipFile(a.bundle) as z:
        if sorted(z.namelist()) != sorted("HSmice." + s for s in EXTS) or z.testzip():
            raise ValueError("Incomplete source bundle")
        data = {s: z.read("HSmice." + s) for s in EXTS}
    records = {s: [line.split() for line in data[s].decode().splitlines()] for s in ("fam","bim","phe")}
    fam, bim, phe = (records[s] for s in ("fam","bim","phe"))
    name = "Haem.MCV.resid"
    if name + "\tBasal hematology\t" not in data["cols"].decode() or len(set(f[1] for f in fam)) != len(fam):
        raise ValueError("Unexpected phenotype annotation or ambiguous FAM IDs")
    col = phe[0].index(name)
    keyed = {r[0]:r[col] for r in phe[1:]}
    if len(keyed) != len(phe)-1 or set(keyed) != {f[1] for f in fam}:
        raise ValueError("FAM and phenotype identifiers differ")
    keep = [i for i,f in enumerate(fam) if keyed[f[1]] != "NA" and math.isfinite(float(keyed[f[1]]))]
    bed=data["bed"]; stride=(len(fam)+3)//4
    if bed[:3]!=b"\x6c\x1b\x01" or len(bed)!=3+len(bim)*stride:
        raise ValueError("Unexpected PLINK SNP-major file size/header")
    filter_counts = {"chr19":0, "complete":0, "maf_at_least_0.05":0}
    out=bytearray(bed[:3]); markers=[]; source_codes=[]
    for j,row in enumerate(bim):
        if row[0]!="19":
            continue
        filter_counts["chr19"]+=1
        calls=[(bed[3+j*stride+i//4] >> (2*(i%4))) & 3 for i in keep]
        if 1 in calls:
            continue
        filter_counts["complete"]+=1
        freq=(2*calls.count(0)+calls.count(2))/(2*len(calls))
        if min(freq,1-freq)<0.05:
            continue
        filter_counts["maf_at_least_0.05"]+=1
        markers.append(row);source_codes.append(calls)
        for k in range(0,len(keep),4):
            out.append(sum(c<<(2*h) for h,c in enumerate(calls[k:k+4])))
    if (len(keep),len(markers))!=(1457,78) or len(set(r[1] for r in markers))!=len(markers):
        raise ValueError("Predeclared measured panel changed")
    a.out.mkdir(parents=True,exist_ok=False)
    def tsv(n,rows):
        with (a.out/n).open("x",encoding="utf8",newline="") as f:
            csv.writer(f,delimiter="\t",lineterminator="\n").writerows(rows)
    tsv("mcv.fam",[fam[i] for i in keep]);tsv("mcv.bim",markers)
    tsv("mcv.pheno",[["FID","IID","MCV"]]+[[*fam[i][:2],keyed[fam[i][1]]] for i in keep])
    tsv("focals.txt",[[markers[round(i*(len(markers)-1)/9)][1]] for i in range(10)])
    (a.out/"mcv.bed").write_bytes(out)
    clean=(a.out/"mcv.bed").read_bytes()
    stride2=(len(keep)+3)//4
    for j,expected in enumerate(source_codes):
        decoded=[(clean[3+j*stride2+i//4]>>(2*(i%4)))&3 for i in range(len(keep))]
        if decoded!=expected:
            raise ValueError("Selected PLINK genotype differs")
    report=dict(status="PASS",source_doi="10.5522/04/24114471.v1",archive_sha256=ARCHIVE,
                source_files=[dict(member=STEM+s,bytes=len(v),sha256=sha(v)) for s,v in data.items()],
                source_animals=len(fam),source_markers=len(bim),measured_phenotype=name,
                measured_animals=len(keep),filtered_markers=filter_counts,focal_markers=(a.out/"focals.txt").read_text().splitlines(),
                genotype_cells_individually_redecoded=len(markers)*len(keep),
                panel_digests={p.name:sha(p.read_bytes()) for p in sorted(a.out.iterdir())})
    (a.out/"STUDY-MOUSE-PANEL.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    main()
