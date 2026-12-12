"""Compare P204 frequency and LD methods using the independently archived GEUVADIS LDLR study."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

import numpy as np

ARCHIVE = "6d041501395e3042d02e1addec12c12ffa8c62b30582507daadc0ad1391c6c3f"
GENOTYPES = "2d9a9da630d5174aa35d0d0ee50de85effdc19b5f548dbc99d4c21ef696779af"


def rows(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf8")),delimiter="\t"))


def compare(actual, expected, tol):
    actual, expected = np.asarray(actual,dtype=float), np.asarray(expected,dtype=float)
    assert actual.shape==expected.shape and np.isfinite(actual).all() and np.isfinite(expected).all()
    delta=float(np.max(np.abs(actual-expected)))
    assert delta <= tol,(delta,tol)
    return delta


def ordered(data, key, order):
    index={r[key]:r for r in data}
    assert len(index)==len(data) and set(index)==set(order)
    return [index[k] for k in order]


def execute(jar, *args):
    flags = ["--no-config","--no-log"] if args[0]=="numpy" else []
    target = Path(args[args.index("--out")+1])
    p=subprocess.run(["java","-jar",str(jar.resolve()),*map(str,args),*flags],capture_output=True,text=True,cwd=target.parent)
    if p.returncode:
        raise RuntimeError(p.stderr[-1500:])


def verify(archive, jar, out):
    assert np.__version__ == "1.23.5"
    assert hashlib.sha256(archive.read_bytes()).hexdigest() == ARCHIVE
    with tarfile.open(archive,"r:gz") as bundle:
        def read(name):
            member=bundle.getmember(name)
            assert member.isfile()
            return bundle.extractfile(member).read()
        geno=read("inputs/genotypes.tsv")
        assert hashlib.sha256(geno).hexdigest()==GENOTYPES
        p=out/"genotypes.tsv"
        p.write_bytes(geno)
        samples=rows(geno)
        names=list(samples[0])[1:]
        x=np.array([[r[k] for k in names] for r in samples],dtype=float)
        assert x.shape==(445,9)
        direct_f=x.mean(axis=0)/2
        direct_m=np.minimum(direct_f,1-direct_f)
        direct_r=np.corrcoef(x.T)
        audit=ordered(rows(read("inputs/variant-audit.tsv")),"id",names)
        assert np.array_equal(x.sum(axis=0),[int(r["mac"]) for r in audit])
        results={}
        for engine in ["native","original"]:
            target=out/engine
            extra=["--python",sys.executable] if engine=="original" else []
            execute(jar,"numpy","gene-ld","--input",p,"--missing","error","--out",target,*extra)
            freqs=ordered(rows((target/"frequencies.tsv").read_bytes()),"id",names)
            assert all((r["n_called"],r["ld_n_called"],r["identity_completed"])==("445","445","false") for r in freqs)
            native_f=[float(r["counted_af"]) for r in freqs]
            native_m=[float(r["maf"]) for r in freqs]
            ld=ordered(rows((target/"ld.tsv").read_bytes()),"id",names)
            mat=np.array([[float(r[k]) for k in names] for r in ld])
            sources={}
            for ver in ["0.1.1.2","0.1.1.5"]:
                prefix="direct-"+ver+"/"
                sumstats=ordered(rows(read(prefix+"sumstats.tsv")),"id",names)
                refmat=ordered(rows(read(prefix+"ld.tsv")),"id",names)
                joined=out/(engine+"-"+ver+"-sumstats.tsv")
                with joined.open("w",newline="",encoding="utf8") as stream:
                    writer=csv.DictWriter(stream,fieldnames=list(sumstats[0]),delimiter="\t",lineterminator="\n")
                    writer.writeheader()
                    for record, estimate in zip(sumstats,native_m):
                        writer.writerow(dict(record,maf=estimate))
                coast=out/(engine+"-"+ver+"-coast")
                execute(jar,"allelic-series","summary","--input",joined,"--ld",target/"ld.tsv","--out",coast)
                def match(file, fields):
                    expected=rows(read(prefix+"summary-"+file+".tsv"))
                    actual=rows((coast/(file+".tsv")).read_bytes())
                    assert [r["test"] for r in actual] == [r["test"] for r in expected]
                    return compare([[r[k] for k in fields] for r in actual],[[r[k] for k in fields] for r in expected],1e-8)
                sources[ver]=dict(max_frequency_difference=compare(native_f,[r["maf"] for r in sumstats],1e-14),
                    max_ld_difference=compare(mat,[[r[k] for k in names] for r in refmat],1e-12),
                    max_coast_p_difference=match("pvalues",["pval"]),max_coast_effect_or_se_difference=match("betas",["beta","se"]))
            results[engine]=dict(numpy_frequency_difference=compare(native_f,direct_f,1e-14),
                numpy_maf_difference=compare(native_m,direct_m,1e-14),numpy_ld_difference=compare(mat,direct_r,1e-12),
                allele_counts_match_audit=True,r_releases=sources)
    return dict(status="PASS",scope="Independent observed GEUVADIS LDLR data",humans=445,variants=9,signed_ld_cells=81,
        negative_off_diagonal_pairs=int(np.count_nonzero(direct_r[np.tril_indices(9,-1)]<0)),
        archive_sha256=ARCHIVE,genotypes_sha256=GENOTYPES,jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),numpy=np.__version__,engines=results)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("jar",type=Path)
    parser.add_argument("private_output",type=Path)
    a=parser.parse_args()
    a.private_output.mkdir(mode=0o700)
    res=verify(a.archive.resolve(),a.jar.resolve(),a.private_output.resolve())
    (a.private_output/"public-summary.json").write_text(json.dumps(res,indent=2)+"\n",encoding="utf8")
