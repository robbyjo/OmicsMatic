#!/usr/bin/env python3
"""Exercise release-specific mtDNA classification and diagnostic outcomes on original public controls."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


PINS = {"2.1.16": "424d17c0e6e9ab4348d06293053a7edfacd24a606790b8badd1391408c48998e",
        "2.1.25": "0197ab269bb1cb12cf033c05c8770900b73cc400a3c93573049641d7e5153ad1",
        "2.4.0": "f11bddf6f2ca792663f82b84268a19bf071c07d64b41a4a4eda2cb2099f1326b"}


def digest(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for n in ["producer", "input-root", "runtime-root", "work", "record"]:
        ap.add_argument("--" + n, required=True, type=Path)
    ap.add_argument("--sha256", required=True)
    a = ap.parse_args()
    producer, inputs, runtime, work = [p.resolve() for p in (a.producer, a.input_root, a.runtime_root, a.work)]
    assert digest(producer) == a.sha256
    jars = {v: runtime / v / "haplogrep.jar" for v in PINS}
    assert all(digest(jars[v]) == h for v, h in PINS.items())
    work.mkdir(exist_ok=False,parents=True)
    hsd = inputs/"test-data/h100.hsd.txt"
    fasta = inputs/"test-data/h100/H100.fasta"
    vcf = inputs/"test-data/vcf/HG00097.vcf"
    real = {p:digest(p) for p in (hsd,fasta,vcf)}
    gzip_hsd = work/"H100.hsd.gz"
    gzip_hsd.write_bytes(gzip.compress(hsd.read_bytes(),mtime=0))
    positive = []
    negative = []

    def cli(source,fmt,version,selected_jar,out,flags):
        return subprocess.run(["java","-jar",str(producer),"haplogrep","classify-original","--input",str(source),
                               "--format",fmt,"--release",version,"--haplogrep-jar",str(selected_jar),
                               *flags,"--out",str(out)],text=True,capture_output=True,timeout=120)

    def compare(name,source,raw,fmt,version,flags,original_flags):
        out=work/name
        direct=work/(name+"-direct")
        direct.mkdir()
        result=direct/"classifications.tsv"
        command=["java","-Djava.io.tmpdir="+str(direct),"-jar",str(jars[version])]
        if version=="2.4.0":
            command.append("classify")
        command.extend(["--in",str(raw),"--format",fmt,"--out",str(result),*original_flags])
        with (direct/"runtime.log").open("w") as log:
            subprocess.run(command,cwd=direct,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=120)
        runner=cli(source,fmt,version,jars[version],out,flags)
        assert runner.returncode==0,(name,runner.stderr)
        assert (out/"classifications.tsv").read_bytes()==result.read_bytes()
        with result.open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        assert rows
        positive.append({"name":name,"release":version,"format":fmt,"complete_report_identical":True,
                         "rows":len(rows),"columns":len(rows[0]),"top_haplogroup":rows[0]["Haplogroup"],
                         "top_quality":float(rows[0]["Overall_Rank"] if version=="2.1.16" else rows[0]["Quality"]),"full_report_sha256":digest(result)})

    compare("compressed-hsd-2.1.16",gzip_hsd,hsd,"hsd","2.1.16",
            ["--hits","1","--extend-report","true"],["--extend-report"])
    compare("published-build17-fasta-2.1.16",fasta,fasta,"fasta","2.1.16",["--phylotree","17"],["--phylotree","17"])
    compare("build17-vcf-2.1.16",vcf,vcf,"vcf","2.1.16",["--phylotree","17"],["--phylotree","17"])
    for version in ("2.1.25","2.4.0"):
        compare("compressed-hsd-"+version, gzip_hsd,hsd,"hsd",version,["--hits","2","--extend-report","true"],
                ["--hits","2","--extend-report"])
    compare("fasta-rsrs-17",fasta,fasta,"fasta","2.4.0",
            ["--phylotree","17","--rsrs","true","--skip-alignment-rules","true"],
            ["--phylotree","17","--rsrs","--skip-alignment-rules"])
    compare("fasta-legacy-rules",fasta,fasta,"fasta","2.1.25",
            ["--fix-nomenclature","true"],["--fixNomenclature"])
    compare("vcf-sites-only",vcf,vcf,"vcf","2.4.0",["--phylotree","17","--chip","true","--het-level","0.6"],
            ["--phylotree","17","--chip","--hetLevel","0.6"])

    def check(name,source,fmt,version,j,flags,expected,message):
        out=work/name
        run=cli(source,fmt,version,j,out,flags)
        assert run.returncode==expected,(name,run.returncode,run.stderr)
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==expected
        assert message.lower() in (out/"WARNINGS.md").read_text().lower(),(name,run.stderr)
        assert not (out/"classifications.tsv").exists() and not list(out.glob("haplogrep-*"))
        negative.append({"name":name,"exit_code":expected,"scientific_reports":0,"diagnostic_verified":True})

    correct=jars["2.4.0"]
    check("missing-input", work/"absent.hsd","hsd","2.4.0",correct,[],3,"input")
    check("missing-runtime",hsd,"hsd","2.4.0",work/"absent.jar",[],3,"release JAR")
    check("wrong-release",hsd,"hsd","2.4.0",jars["2.1.25"],[],3,"SHA-256")
    check("unsupported-kimura",hsd,"hsd","2.4.0",correct,["--metric","kimura"],2,"metric")
    check("missing-reference-pair",hsd,"hsd","2.4.0",correct,["--rsrs","true"],2,"tree and weights")
    check("wrong-chip-format",hsd,"hsd","2.4.0",correct,["--chip","true"],2,"VCF")
    check("unsupported-old-heteroplasmy",vcf,"vcf","2.1.25",jars["2.1.25"],["--het-level",".8"],2,"2.4.0")
    check("unsupported-2.1.16-multiple-hits",hsd,"hsd","2.1.16",jars["2.1.16"],["--hits","2"],2,"one top hit")
    check("unsupported-2.1.16-rule-switch",fasta,"fasta","2.1.16",jars["2.1.16"],["--fix-nomenclature","true"],2,"2.1.25")
    unknown=work/"all-ambiguous.fasta"
    unknown.write_text(">uncalled\n"+"N"*16569+"\n")
    check("upstream-zero-exit-without-classifications",unknown,"fasta","2.1.16",jars["2.1.16"],[],2,"did not complete")
    nuclear=work/"nuclear.vcf"
    nuclear.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\nchr1\t72\t.\tA\tG\t.\tPASS\t.\tGT\t1\n")
    check("nuclear-vcf",nuclear,"vcf","2.4.0",correct,[],2,"mitochondrial")
    collision=work/"headers.fasta"
    collision.write_text(">record|x first\nACGT\n>record_x second\nACGT\n")
    check("colliding-identities",collision,"fasta","2.4.0",correct,[],2,"collide")
    bad=work/"would-be-omitted.hsd"
    bad.write_text("orange\t1-16569\t?\t263G\n")
    check("silent-source-header-loss",bad,"hsd","2.4.0",correct,[],2,"skip the first sample")
    protected=work/"existing"
    protected.mkdir()
    (protected/"keep").write_text("preserved")
    assert cli(hsd,"hsd","2.4.0",correct,protected,[]).returncode==2
    assert [p.name for p in protected.iterdir()]==["keep"] and (protected/"keep").read_text()=="preserved"
    negative.append({"name":"existing-output","exit_code":2,"scientific_reports":0,"diagnostic_verified":True})
    assert all(digest(p)==h for p,h in real.items()) and all(digest(jars[v])==PINS[v] for v in jars)
    a.record.write_text(json.dumps({"status":"PASS","producer_sha256":a.sha256,"official_jar_sha256":PINS,
        "original_public_input_sha256":{str(p.relative_to(inputs)):h for p,h in real.items()},
        "positive":positive,"diagnostics":negative,"all_reports_byte_identical":True,
        "all_original_inputs_and_engines_unchanged":True,
        "vcf_sites_only_scope":"Technical probe of the original chip setting on the published HG00097 VCF. It restricts the covered range to listed sites."},indent=2)+"\n")


if __name__=="__main__":
    main()
