"""Compare the packaged September source workflow and native writer with published downstream software."""
import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def execute(cwd,name,cmd,expected=0):
    with (cwd/(name+".log")).open("xb") as log:
        code = subprocess.run([str(a) for a in cmd], cwd=cwd, stdout=log, stderr=subprocess.STDOUT).returncode
    if code != expected:
        raise ValueError(f"{name} returned {code}; expected {expected}")


def check_index(directory, ref):
    import sqlite3
    with sqlite3.connect((directory/"pseudovariants.bgen.bgi").as_uri()+"?mode=ro",uri=True) as x, \
            sqlite3.connect((ref/"pseudovariants.bgen.bgi").as_uri()+"?mode=ro",uri=True) as y:
        if x.execute("SELECT * FROM Variant ORDER BY file_start_position").fetchall() != y.execute("SELECT * FROM Variant ORDER BY file_start_position").fetchall():
            raise ValueError("Original and packaged BGI variant tables differ")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","source","python","measured","references","plink","regenie","out"):
        parser.add_argument("--"+key,type=lambda p:Path(p).absolute(),required=True)
    args=parser.parse_args()
    m=args.measured
    out=args.out
    out.mkdir()
    cmd=["java","-jar",args.jar,"bgen-writer","deeprvat-original","--burdens",m/"burdens.zarr","--genes",m/"genes.npy",
         "--samples",m/"sample_ids.zarr","--xy",m/"xy","--metadata",m/"gene-metadata.parquet","--gtf",m/"references/genes.gtf",
         "--source",args.source,"--python",args.python]
    checks={}
    for label,repeat,reference in [("first","0","first"),("penultimate","-2","first"),("last","-1","last"),("mean","mean","mean")]:
        target=out/("pkg-"+label)
        execute(out,label,cmd+["--repeat",repeat,"--out",target])
        ref=args.references/("original-"+reference)
        for name in ("pseudovariants.bgen","pseudovariants.sample"):
            if sha(target/name)!=sha(ref/name):
                raise ValueError(label+" original output mismatch for "+name)
        check_index(target,ref)
        checks[label]=json.loads((target/"conversion.json").read_bytes())
    negative=out/"bad-source"
    fake=out/"wrong-associate.py"
    fake.write_text('raise AssertionError("an unverified source must never run")\n')
    changed=list(cmd);changed[changed.index("--source")+1]=fake
    execute(out,"source-digest",changed+["--repeat","mean","--out",negative],2)
    assert not (negative/"pseudovariants.bgen").exists() and "Restore associate.py" in (negative/"WARNINGS.md").read_text()
    bad=out/"out-of-range"
    execute(out,"repeat-range",cmd+["--repeat","2","--out",bad],2)
    assert not (bad/"pseudovariants.sample").exists() and "repeat" in (bad/"WARNINGS.md").read_text().lower()
    driver=Path(__file__).with_name("downstream.py")
    downstream={}
    for kind in ("source","native"):
        if kind=="source":
            file=out/"pkg-mean/pseudovariants.bgen"
            sample=out/"pkg-mean/pseudovariants.sample"
        else:
            directory=out/"native-mean"
            execute(out,"native",["java","-jar",args.jar,"bgen-writer","impairment","--scores",m/"scores-average.tsv",
                                  "--genes",m/"genes.tsv","--out",directory])
            file=directory/"data.bgen"
            sample=directory/"data.sample"
        execute(out,"downstream-"+kind,[args.python,"-I","-B",driver,"--plink",args.plink,"--regenie",args.regenie,
                "--scores",m/"scores-average.tsv","--genes",m/"genes.tsv","--sample",sample,"--bgen",file,"--out",out/kind])
        downstream[kind]=json.loads((out/kind/"DOWNSTREAM.json").read_bytes())
    for key in ("plink_by_allele","regenie","max_complement_error"):
        assert downstream["source"][key]==downstream["native"][key],key

    base=out/"source"
    filtered=out/"explicit-zero-info"
    execute(out,"explicit-zero-info",[args.regenie,"--step",2,"--qt","--ignore-pred","--ref-first","--bgen",
            out/"pkg-mean/pseudovariants.bgen","--sample",out/"pkg-mean/pseudovariants.sample","--phenoFile",
            base/"test-phenotype.txt","--covarFile",base/"test-covariate.txt","--bsize",8,"--threads",1,
            "--minMAC",0.5,"--minINFO",0,"--out",filtered])
    accepted=len((out/"explicit-zero-info_trait.regenie").read_text().splitlines())-1
    assert accepted==0
    output=dict(status="PASS",jar_sha256=sha(args.jar),source_commit=checks["mean"]["source_commit"],
                reference_source_sha256=sha(args.source),packaged_source_controls=checks,
                source_binary_and_sample_bytes_matched=True,bgi_variant_tables_matched=True,
                invalid_source_exit=2,invalid_repeat_exit=2,downstream=downstream,
                explicit_zero_minINFO_results=accepted,implicit_minINFO_results=downstream["source"]["regenie"]["genes"],
                scope="The public score panel is generated from measured human variants. The quantitative phenotype is a test control.")
    (out/"ZARR-DOWNSTREAM.json").write_text(json.dumps(output,indent=2)+"\n")
    print("Verified four packaged repeat choices, rejection controls, PLINK dosage and REGENIE association results.")


if __name__=="__main__":
    main()
