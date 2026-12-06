"""Verify IntOGen entry points, scientific controls, status bundles and embedded v2023 resources."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree
from zipfile import ZipFile


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar",type=Path,required=True)
    ap.add_argument("--java",required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    area=args.out.resolve()
    area.mkdir()
    jar=args.jar.resolve()
    gradle=jar.parent.parent
    source=Path(__file__).resolve().parents[3]
    record=dict(status="PASS",jar_sha256=digest(jar),jar_bytes=jar.stat().st_size)
    classes={}
    resources={}
    with ZipFile(jar) as z:
        for item in z.namelist():
            if item.startswith("org/jlinalg/cli/Intogen") and item.endswith(".class"):
                b=z.read(item)
                assert b==(gradle/"classes/java/main"/item).read_bytes(),item
                classes[item]=hashlib.sha256(b).hexdigest()
            if item.startswith("org/jlinalg/omics/intogen/") and not item.endswith("/"):
                b=z.read(item)
                assert b==(source/"src/main/resources"/item).read_bytes()
                resources[item]=hashlib.sha256(b).hexdigest()
    assert classes and len(resources)==2
    record["tested_jar_class_sha256"]=classes
    record["packaged_resource_sha256"]=resources
    record["local_tests"]={}
    for f in (gradle/"test-results/test").glob("TEST-org.jlinalg.cli.Intogen*Test.xml"):
        suite=ElementTree.parse(f).getroot()
        assert all(suite.get(k)=="0" for k in ("failures","errors","skipped"))
        record["local_tests"][suite.get("name")]=int(suite.get("tests"))
    assert len(record["local_tests"])==2 and sum(record["local_tests"].values())>=11
    cases={}
    def run(name,code,*args_):
        dest=area/name
        cmd=[args.java,"-jar",str(jar),"intogen",*map(str,args_),"--out",str(dest)]
        proc=subprocess.run(cmd,capture_output=True,text=True,timeout=60)
        assert proc.returncode==code,(name,proc.stdout,proc.stderr)
        status=json.loads((dest/"analysis-status.json").read_bytes())
        assert status["exit_code"]==code and (dest/"manifest.yaml").is_file()
        if code:
            assert (dest/"WARNINGS.md").read_text(encoding="utf-8").strip() in proc.stderr
            for product in ("ranking.tsv","stouffer.tsv","results","cohort.05.out.gz","cohort.dndscv.tsv.gz"):
                assert not (dest/product).exists(),(name,product)
        assert not (dest/"work").exists() and not (dest/"products").exists()
        cases[name]=status
        return dest
    def write(name,data):
        p=area/name
        p.write_bytes(data.encode())
        return p

    export=run("source",0,"export-source")
    metadata=json.loads((source/"docs/literature/intogen/SOURCES.json").read_bytes())
    for name,sha in metadata["files"].items():
        assert digest(export/"v2023"/name)==sha,name
    method_list="oncodriveclustl dndscv oncodrivefml hotmaps smregions cbase mutpanning".split()
    methods="\t".join(method_list)
    w=write("weights.tsv",methods+"\tObjective_Function\n1\t0\t0\t0\t0\t0\t0\t0.87\n")
    pv=write("p.tsv","SYMBOL\t"+"\t".join("PVALUE_"+m for m in method_list)+"\nX\t0.12\t1\t1\t1\t1\t1\t1\n")
    f=write("f.tsv","SYMBOL\tQ_VALUE\tSAMPLES\tMUTS\tMUTS_RECURRENCE\nX\t0.50\t2\t2\t1\n")
    c=write("c.tsv","Gene Symbol\nX\n")
    out=run("weighted",0,"stouffer","--weights",w,"--pvalues",pv,"--fml",f,"--cgc",c)
    row=(out/"stouffer.tsv").read_text().splitlines()[1].split("\t")
    assert all(abs(float(x)-.12)<1e-14 for x in row[1:5])
    run("without-cgc",0,"stouffer","--weights",w,"--pvalues",pv,"--fml",f)
    b=write("votes.tsv","METHOD\tSYMBOL\tRANK\noncodriveclustl\tX\t1\noncodriveclustl\tY\t2\n")
    out=run("election",0,"schulze","--weights",w,"--ballots",b,"--cgc",c)
    assert [(r.split("\t")[0],r.split("\t")[1]) for r in (out/"ranking.tsv").read_text().splitlines()[1:]]==[("X","1"),("Y","2")]
    bad=write("duplicates.tsv","METHOD\tSYMBOL\tRANK\noncodriveclustl\tX\t1\noncodriveclustl\tX\t1\n")
    run("invalid-ballot",2,"schulze","--weights",w,"--ballots",bad)
    run("missing-panel",3,"dndscv-original","--mutations",pv,"--datasets",area)
    run("missing-combination-references",3,"combine-original","--datasets",area)
    run("missing-nextflow-images",3,"run-original","--input",pv,"--datasets",area,"--containers",area)
    flags=[arg for m in method_list for arg in ("--"+m,str(pv))]
    run("missing-ballot-runtime",3,"ballots-original","--python",area/"absent-python",*flags)
    record["packaged_cases"]=cases
    (area/"build.json").write_bytes((json.dumps(record,indent=2)+"\n").encode())
    print(record["jar_sha256"],len(cases),"packaged controls;",sum(record["local_tests"].values()),"JUnit tests")


if __name__=="__main__":
    main()
