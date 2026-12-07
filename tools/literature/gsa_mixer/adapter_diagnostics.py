"""Exercise the packaged GSA-MiXeR status/diagnostic contract and compare both real tutorial splits with the original source."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import shutil
from pathlib import Path
import subprocess

def digest(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src,"sha256").hexdigest()

def check(o):
    d=o.scratch
    d.mkdir()
    refs=o.fixture
    missing=d/"missing"
    empty=d/"empty"
    empty.touch()
    bad=d/"bad.chr.tsv"
    bad.write_text("CHROM\tSNP\n21\trs1\n")
    absent_chrom=d/"no.autosomal.match.tsv"
    absent_chrom.write_text("CHR\tSNP\nX\trs1\n")
    wrong=d/"wrong-source"
    (wrong/"mixer").mkdir(parents=True)
    for n in ("version.py","mixer/cli.py","mixer/libbgmg.py","mixer/utils.py","mixer/utils_obsolete.py"):
        shutil.copyfile(o.runtime/"precimed"/n,wrong/n)
    fake_driver=wrong/"mixer.py"
    fake_driver.write_text("raise RuntimeError('incompatible source')\n")
    trait=refs/"trait1.sumstats.gz"
    standard={"runtime-dir":o.runtime,"chr2use":"21-22","trait1-file":trait}
    input_base={"bim-file":refs/"g1000_eur_hm3_chr@.bim","ld-file":refs/"g1000_eur_hm3_chr@.ld"}
    testcases=[
        ("missing-trait","split",3,"SKIP3",{**standard,"trait1-file":missing}),
        ("missing-python","split",3,"Cannot launch",{**standard,"python":missing}),
        ("missing-runtime","split",3,"SKIP3",{**standard,"runtime-dir":missing}),
        ("changed-driver","split",3,"Incompatible",{**standard,"mixer-py":fake_driver}),
        ("missing-packed-input","prepare-ld",3,"SKIP3",{"chr2use":"21","bim-file":missing,"ld-file":missing}),
        ("missing-shared-lib","prepare-ld",3,"SKIP3",{"runtime-dir":o.runtime,"chr2use":"21-22",**input_base,"lib":missing}),
        ("empty-trait","split",2,"nonempty",{**standard,"trait1-file":empty}),
        ("malformed-source-header","split",2,"FAIL2",{**standard,"trait1-file":bad}),
        ("zero-matching-snp","split",2,"No GWAS rows",{**standard,"trait1-file":absent_chrom}),
        ("invalid-autosome","split",2,"autosomes",{**standard,"chr2use":"21-44"}),
        ("duplicate-autosome","split",2,"Repeated",{**standard,"chr2use":"21,21"}),
        ("missing-setting","baseline",2,"--bim-file",{"chr2use":"21"}),
        ("tutorial-chromosome-split","split",0,"",standard),
    ]
    def run(case):
        name,op,rc,text,args=case
        out=d/name
        cmd=[o.java,"-jar",str(o.jar),"gsa-mixer",op,"--out",str(out)]
        for key,value in args.items(): cmd.extend(["--"+key,str(value)])
        a=subprocess.run(cmd,capture_output=True,text=True)
        assert a.returncode==rc,(name,a.returncode,a.stderr)
        status=json.loads((out/"analysis-status.json").read_bytes())
        assert status["exit_code"]==rc,(name,status)
        record={"exit_code":rc,"status":status["status"]}
        if rc:
            warning=(out/"WARNINGS.md").read_text()
            assert text.lower() in warning.lower() and warning in a.stderr and not (out/"results.tsv").exists(),(name,warning,a.stderr)
            assert not (out/"original").exists(),name
            record.update(first_warning=warning.splitlines()[0],partial_original_preserved=(out/"diagnostic-original").exists())
        return name,record
    with ThreadPoolExecutor(max_workers=2) as pool:
        cases=dict(pool.map(run,testcases))
    directory=d/"direct"
    directory.mkdir()
    subprocess.run([str(o.runtime/"bin/python"),str(o.runtime/"precimed/mixer.py"),"split_sumstats","--trait1-file",str(trait),
                    "--chr2use","21-22","--out",str(directory/"trait.chr@.sumstats.gz")],check=True,capture_output=True)
    counts=Counter()
    for c in (21,22):
        n=f"trait.chr{c}.sumstats.gz"
        first=(directory/n)
        second=(d/"tutorial-chromosome-split"/"original"/n)
        with gzip.open(first,"rb") as f, gzip.open(second,"rb") as g:
            left=f.read(); right=g.read()
        assert left==right
        dec=left.decode().splitlines()
        observed=list(csv.DictReader(dec,delimiter="\t"))
        assert observed and {x["CHR"] for x in observed}=={str(c)}
        counts[c]=dict(rows=len(observed),uncompressed_sha256=hashlib.sha256(left).hexdigest(),all_columns_byte_identical=True)
    record=cases["tutorial-chromosome-split"]
    record["chromosomes"]=dict(counts)
    record["input_sha256"]=digest(trait)
    repeat=subprocess.run([o.java,"-jar",str(o.jar),"gsa-mixer","split","--out",str(d/"tutorial-chromosome-split")],capture_output=True,text=True)
    assert repeat.returncode==2 and "already exists" in repeat.stderr
    record["existing_output_protected"]=True
    return dict(status="PASS",jar_sha256=digest(o.jar),source_commit="ab28c098d5394b1c95c0f3494915da4e825e0d3e",
                scope="Actual original two-chromosome tutorial data and pinned release program. Unavailable dependencies and invalid inputs produced no admitted results.",
                cases=cases)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("scratch","fixture","runtime","jar","report"):
        p.add_argument("--"+field,required=True,type=Path)
    p.add_argument("--java",default="java")
    opts=p.parse_args()
    opts.report.write_text(json.dumps(check(opts),indent=2)+"\n")
