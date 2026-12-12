"""Validate the full LDLR signed LD matrix and all published VCF allele counts and frequencies."""
import argparse
import csv
from decimal import Decimal
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

SHA256 = "d920e38af14e53e0d4eb69f4ac38dac945a946f9fa2bc816e9d83667a1c69cdd"
GENERATION = "1796653352262433"
CALLS = {"0|0":0,"0|1":1,"1|0":1,"1|1":2,"0/0":0,"0/1":1,"1/0":1,"1/1":2}


def read_vcf(path):
    variants, genotype, info = [], [], []
    n=0
    with gzip.open(path,"rt",encoding="utf8") as stream:
        for line in stream:
            if line.startswith("##"):
                continue
            row=line.rstrip("\r\n").split("\t")
            if row[0]=="#CHROM":
                n=len(row)-9
                assert n==2504 and len(set(row[9:]))==n
                continue
            assert n and len(row)==9+n and row[8]=="GT"
            assert row[0]=="19" and 11200038<=int(row[1])<=11244492 and len(row[3])==len(row[4])==1
            genotype.append(np.fromiter((CALLS[v] for v in row[9:]),dtype=np.int8,count=n))
            variants.append(":".join([row[0],row[1],row[3],row[4]]))
            meta=dict(v.split("=",1) for v in row[7].split(";") if "=" in v)
            info.append((int(meta["AC"]),int(meta["AN"]),Decimal(meta["AF"])))
    assert len(variants)==len(set(variants))==1457
    return variants,np.array(genotype),info


def verify(vcf, jar, out):
    assert np.__version__=="1.23.5" and hashlib.sha256(vcf.read_bytes()).hexdigest()==SHA256
    names,x,info=read_vcf(vcf)
    m,n=x.shape
    ac=x.sum(axis=1,dtype=np.int64)
    af=x.mean(axis=1)/2
    maf=np.minimum(af,1-af)
    max_print_error=0.
    for i,(reported_ac,reported_an,printed_af) in enumerate(info):
        assert ac[i]==reported_ac and 2*n==reported_an
        exact=Decimal(reported_ac)/Decimal(reported_an)
        assert exact.quantize(Decimal(1).scaleb(printed_af.as_tuple().exponent))==printed_af
        max_print_error=max(max_print_error,float(abs(exact-printed_af)))
    with TemporaryDirectory(dir=out) as tmp:
        matrix=Path(tmp)/"reference.tsv"
        with matrix.open("w",encoding="utf8",newline="") as stream:
            writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
            writer.writerow(["id",*names])
            writer.writerows(zip(range(n),*x))
        result=out/"native"
        run=subprocess.run(["java","-Xmx768m","-jar",str(jar),"numpy","gene-ld","--input",str(matrix),"--out",str(result),
                            "--missing","error","--no-config","--no-log"],capture_output=True,text=True)
        if run.returncode:
            raise ValueError(run.stderr[-1100:])
    with (result/"frequencies.tsv").open() as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    assert [r["id"] for r in rows]==names
    assert all(int(r["n_called"])==n and int(r["ld_n_called"])==n and r["identity_completed"]=="false" for r in rows)
    assert np.array_equal(af,np.array([float(r["counted_af"]) for r in rows]))
    assert np.array_equal(maf,np.array([float(r["maf"]) for r in rows]))
    with np.errstate(invalid="ignore",divide="ignore"):
        reference=np.corrcoef(x)
    max_difference=0.
    finite=0
    with (result/"ld.tsv").open() as stream:
        reader=csv.reader(stream,delimiter="\t")
        assert next(reader)==["id",*names]
        for i,name in enumerate(names):
            row=next(reader)
            assert row[0]==name and len(row)==m+1
            measured=np.asarray(row[1:],dtype=float)
            good=np.isfinite(reference[i])
            assert np.array_equal(np.isnan(measured),~good) and not np.isinf(measured).any()
            finite+=int(np.count_nonzero(good))
            if np.any(good):
                max_difference=max(max_difference,float(np.max(np.abs(measured[good]-reference[i,good]))))
        assert next(reader,None) is None
    assert max_difference < 1e-12
    return dict(status="PASS",reference="1000 Genomes phase 3, GRCh37 LDLR interval, biallelic SNPs",vcf_sha256=SHA256,
                gcs_generation=GENERATION,jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),numpy=np.__version__,
                samples=n,variants=m,observed_diploid_calls=int(x.size),allele_denominator=2*n,matching_reported_AC=m,
                matching_reported_AN=m,matching_printed_AF=m,max_printed_AF_rounding_error=max_print_error,
                af_above_half=int(np.count_nonzero(af>.5)),monomorphic=int(np.count_nonzero(maf==0)),
                java_counted_frequencies_exact=m,java_minor_frequencies_exact=m,signed_ld_cells=m*m,
                finite_signed_ld_cells=finite,undefined_cells_preserved=m*m-finite,max_signed_ld_difference=max_difference)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vcf",type=Path)
    parser.add_argument("jar",type=Path)
    parser.add_argument("private_output",type=Path)
    args=parser.parse_args()
    os.umask(0o077)
    args.private_output.mkdir(mode=0o700)
    value=verify(args.vcf,args.jar.resolve(),args.private_output.resolve())
    (args.private_output/"public-summary.json").write_text(json.dumps(value,indent=2)+"\n",encoding="utf8")
