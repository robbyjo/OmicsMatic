#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare original 1.0.0 CLI and mkarv products with installed public ataqv routes on human inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def run(cmd,root,log):
    with (root/log).open("wb") as out:
        return subprocess.run(list(map(str,cmd)),cwd=root,stdout=out,stderr=subprocess.STDOUT).returncode


def sanity_case(source,bin_dir,jar,root,case):
    test=source/"testdata"
    simple=case=="plain"
    grouped=case=="groups"
    single=case=="single"
    stem="SRR891275" if single else "test"
    bam=test/(stem+".bam")
    direct=["--threads","2" if grouped else "1"]
    adapter=["--threads","2" if grouped else "1"]
    if not simple:
        direct.extend(["--peak-file",test/(stem+".peaks.gz"),"--tss-file",test/"hg19.tss.refseq.bed.gz"])
        adapter.extend(["--peaks",test/(stem+".peaks.gz"),"--tss",test/"hg19.tss.refseq.bed.gz"])
        if not single:
            for exclude in ("exclude.dac.bed.gz","exclude.duke.bed.gz"):
                direct.extend(["--excluded-region-file",test/exclude]);adapter.extend(["--exclude",test/exclude])
        else:
            direct.extend(["--tss-extension","200"]);adapter.extend(["--tss-extension","200"])
    if not grouped:
        name=stem if single else ("controls" if simple else "primary")
        for args in (adapter,direct):args.extend(["--ignore-read-groups","--name",name])
    raw=root/(case+".json");pack=root/("package-"+case)
    with ThreadPoolExecutor(max_workers=2) as ex:
        job=ex.submit(run,[bin_dir/"ataqv",*direct,"--metrics-file",raw,"human",bam],root,case+".direct.log")
        status=run(["java","-jar",jar,"ataqv","qc-original","--bam",bam,"--organism","human","--bin-dir",bin_dir,
                    *adapter,"--out",pack],root,case+".package.log")
        assert job.result()==status==0,case
    original=json.loads(raw.read_text())
    packaged=json.loads((pack/"metrics.json").read_text())
    assert all(set(r)=={"ataqv_version","timestamp","metrics"} for r in original+packaged)
    assert [r["metrics"] for r in original]==[r["metrics"] for r in packaged] and len(original)>0
    assert all(r["ataqv_version"]=="1.0.0" and r["timestamp"] for r in original+packaged)
    table=list(csv.DictReader((pack/"summary.tsv").open(),delimiter="\t"))
    assert len(table)==len(original)
    rows=[]
    for r,t in zip(original,table):
        m=r["metrics"]
        assert t["name"]==m["name"] and int(t["hqaa"])==m["hqaa"]
        if simple:assert t["fraction_hqaa_in_peaks"]==t["tss_enrichment"]=="NA"
        else:
            assert math.isclose(float(t["fraction_hqaa_in_peaks"]),m["hqaa_in_peaks"]/m["hqaa"])
            assert float(t["tss_enrichment"])==m["tss_enrichment"]
        subset={k:m[k] for k in ["name","total_reads","hqaa","hqaa_in_peaks","hqaa_overlapping_peaks_percent","tss_enrichment","total_peaks"]}
        subset.update(all_original_metric_fields_equal=True,top_level_metric_fields=len(m),
                      original_metrics_sha256=hashlib.sha256(json.dumps(m,sort_keys=True,separators=(",",":")).encode()).hexdigest())
        rows.append(subset)
    if simple or grouped:assert (pack/"WARNINGS.md").is_file()
    return {"case":case,"groups":rows,"full_record_comparison":"All nested metrics values and original version equal. Wall-clock timestamps independently present."}


def report_case(source,bin_dir,jar,root):
    raw=root/"viewer-direct"
    wrapped=root/"viewer-packaged"
    input_names=("pooled","groups")
    direct=[sys.executable,bin_dir/"mkarv","--concurrency","2",raw,*[root/(n+".json") for n in input_names]]
    cmd=["java","-jar",jar,"ataqv","report-original","--bin-dir",bin_dir,"--threads","2","--out",wrapped]
    for n in input_names:
        path=root/("package-"+n)/"metrics.json"
        if n=="groups":
            compressed=root/"groups.metrics.json.gz"
            compressed.write_bytes(gzip.compress(path.read_bytes(),mtime=0))
            path=compressed
        cmd.extend(["--metrics",path])
    assert run(direct,root,"viewer.direct.log")==run(cmd,root,"viewer.package.log")==0
    actual=wrapped/"viewer"
    files=lambda base:{p.relative_to(base).as_posix() for p in base.rglob("*") if p.is_file()}
    assert files(raw)==files(actual)
    evidence={}
    for f in sorted(files(raw)):
        if f.endswith(".gz"):
            b1=gzip.decompress((raw/f).read_bytes());b2=gzip.decompress((actual/f).read_bytes())
        else:
            b1=(raw/f).read_bytes();b2=(actual/f).read_bytes()
        assert b1==b2,f
        evidence[f]=hashlib.sha256(b1).hexdigest()
    script=(actual/"js/configuration.js").read_text().strip()
    config=json.loads(script[len("ataqv.configure("):-2])
    assert set(config["metrics"])=={"primary","SRR891275","SRR891278"}
    # These are original deployed viewer records; their reduced schema cannot be used as raw mkarv inputs.
    demo=[]
    for p in sorted((source/"docs/demo/data").glob("*.json.gz")):
        record=json.loads(gzip.decompress(p.read_bytes()))[0]
        demo.append({"file":p.name,"total_reads":record["total_reads"],"hqaa":record["hqaa"]})
    assert len(demo)==13
    return dict(compared_files=len(evidence),hashes=evidence,compression_metadata="Gzip data compared after decompression",
                qualified_libraries=sorted(config["metrics"]),published_viewer_only_libraries=demo)

def empty_intervals(source,bin_dir,jar,root):
    """A valid BED with mitochondrial-only intervals leaves no autosomal TSS or peaks."""
    bed=root/"no-autosomal-intervals.bed"
    bed.write_text("chrM\t1000\t1001\tmitochondrial_control\t0\t+\n")
    bam=source/"testdata/test.bam"
    raw=root/"no-autosomal.json"
    out=root/"package-no-autosomal"
    direct=[bin_dir/"ataqv","--peak-file",bed,"--tss-file",bed,"--name","empty","--ignore-read-groups","--metrics-file",raw,"human",bam]
    packed=["java","-jar",jar,"ataqv","qc-original","--bin-dir",bin_dir,"--bam",bam,"--peaks",bed,"--tss",bed,"--name","empty","--ignore-read-groups","--out",out]
    assert run(direct,root,"no-autosomal.direct.log")==run(packed,root,"no-autosomal.package.log")==0
    m=json.loads(raw.read_text())[0]["metrics"]
    assert json.loads((out/"metrics.json").read_text())[0]["metrics"]==m
    t=next(csv.DictReader((out/"summary.tsv").open(),delimiter="\t"))
    w=(out/"WARNINGS.md").read_text().lower()
    assert m["tss_enrichment"]==0 and m["tss_coverage"] is None and t["tss_enrichment"]=="NA"
    assert m["total_peaks"]==0 and "no eligible peaks" in w and "tss enrichment is undefined" in w
    return dict(input="chrM-only BED on the measured human BAM",all_original_metrics_equal=True,
                original_tss_enrichment=0,original_tss_coverage=None,original_total_peaks=0,derived_tss_enrichment="NA")


def failures(source,bin_dir,jar,root):
    test=source/"testdata"
    unindexed=root/"unindexed.bam"
    shutil.copyfile(test/"test.bam",unindexed)
    template=json.loads((root/"pooled.json").read_text())
    template[0]["metrics"]["name"]="../outside"
    unsafe=root/"unsafe.json";unsafe.write_text(json.dumps(template))
    flat=next((source/"docs/demo/data").glob("*.json.gz"))
    cases=[
        ("short-TSS-window","qc-original",["--bin-dir",bin_dir,"--bam",test/"test.bam","--tss",test/"hg19.tss.refseq.bed.gz","--tss-extension","49"],2,"at least 50"),
        ("absent-runtime","qc-original",["--bin-dir",root/"absent-runtime-bin","--bam",test/"test.bam"],3,"--bin-dir"),
        ("missing-index","qc-original",["--bin-dir",bin_dir,"--bam",unindexed,"--tss",test/"hg19.tss.refseq.bed.gz"],3,"samtools index"),
        ("wrong-report-schema","report-original",["--bin-dir",bin_dir,"--metrics",flat],2,"viewer data"),
        ("duplicate-report-name","report-original",["--bin-dir",bin_dir,"--metrics",root/"pooled.json","--metrics",root/"pooled.json"],2,"duplicate metrics name"),
        ("unsafe-report-name","report-original",["--bin-dir",bin_dir,"--metrics",unsafe],2,"filename")]
    results=[]
    for name,op,flags,expected,phrase in cases:
        dest=root/name
        status=run(["java","-jar",jar,"ataqv",op,*flags,"--out",dest],root,name+".log")
        warning=(dest/"WARNINGS.md").read_text().lower()
        assert status==expected and phrase.lower() in warning and not (dest/"viewer").exists() and not (dest/"metrics.json").exists(),(name,status,warning)
        results.append(dict(case=name,exit=status,action_in_warning=phrase,partial_science_products=False))
    return results


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("source","bin-dir","jar","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    a=parser.parse_args()
    src=a.source.resolve();bin_dir=a.bin_dir.resolve();jar=a.jar.resolve();root=a.out.resolve()
    root.mkdir(parents=True,exist_ok=False)
    with ThreadPoolExecutor(2) as pool:
        cases=list(pool.map(lambda n:sanity_case(src,bin_dir,jar,root,n),["pooled","groups","single","plain"]))
    reports=report_case(src,bin_dir,jar,root)
    negatives=failures(src,bin_dir,jar,root)
    boundary=empty_intervals(src,bin_dir,jar,root)
    result={"scope":"Two real public human ATAC-seq BAM controls subsampled by the upstream authors; see testdata/mktd.sh for categories. Published 13-library viewer data are separate.",
            "release":"1.0.0","source_revision":"0c9571f6fd50cb31482c90e407e6f0b95843b028","package_sha256":sha(jar),
            "original_binary_sha256":sha(bin_dir/"ataqv"),"original_reporter_sha256":sha(bin_dir/"mkarv"),"qc":cases,"mkarv":reports,"negative_controls":negatives,"no_eligible_intervals":boundary,
            "input_sha256":{p.name:sha(p) for p in sorted((src/"testdata").iterdir()) if p.is_file()}}
    (root/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(result,indent=2)+"\n")
    print("PASS",len(cases),"QC comparisons;",reports["compared_files"],"viewer files;",len(negatives),"recovery cases")


if __name__=="__main__":main()
