"""Run P131's original three-stage MAGMA workflow on the released EUR tutorial panel and open study GO memberships."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

FACTORS = ("CVD", "Gastro", "Immune", "Metab")

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def run(command, where, log):
    with (where / log).open("wb") as output:
        result = subprocess.run(list(map(str,command)),cwd=where,stdout=output,stderr=subprocess.STDOUT,check=False)
    if result.returncode:
        raise RuntimeError(f"Exit {result.returncode}, inspect {where / log}")

def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))

def locations(o):
    annotation=o.study/"annotations"
    actual={x["GENE"]:(x["CHR"],x["FROM"],x["TO"]) for x in rows(annotation/"gene-regional.tsv") if x["GO"]=="coding_genes"}
    source=json.loads((annotation/"STUDY-ANNOTATIONS.json").read_bytes())
    compare={item["study_term"]:[] for item in source["groups"] if item["included_in_regional_test"]}
    for row in rows(annotation/"gene-tests.tsv"):
        if row["GO"] in compare:
            assert row["GENE"] in actual
            compare[row["GO"]].append(row["GENE"])
    assert len(actual)==635 and sorted(len(set(v)) for v in compare.values())==[2,33,41]
    genes=o.scratch/"regional.genes.loc"
    groups=o.scratch/"regional.set-annot"
    genes.write_text("".join("\t".join((g,*x))+"\n" for g,x in actual.items()))
    groups.write_text("".join("\t".join((name,*sorted(set(members))))+"\n" for name,members in compare.items()))
    return dict(genes=len(actual),memberships={k:len(v) for k,v in compare.items()},
                skipped={item["study_term"]:item["matched_coding_genes_chr21_22"] for item in source["groups"] if not item["included_in_regional_test"]},
                annotation_sha256={p.name:sha(p) for p in [genes,groups,annotation/"gene-regional.tsv",annotation/"gene-tests.tsv",annotation/"STUDY-ANNOTATIONS.json"]})

def direct(o):
    o.scratch.mkdir()
    sources=locations(o)
    prefix=o.scratch/"direct"
    prefix.mkdir()
    def one(factor):
        d=prefix/factor
        d.mkdir()
        trait=o.study/"data"/f"MDD_{factor}_Factor.mixer.tsv.gz"
        with gzip.open(trait,"rb") as s,(d/"trait.tsv").open("wb") as t:
            shutil.copyfileobj(s,t)
        try:
            run([o.magma,"--snp-loc",str(o.bfile)+".bim","--gene-loc",o.scratch/"regional.genes.loc","--out","magma.step1","--annotate","window=10"],d,"annotate.run.log")
            run([o.magma,"--pval","trait.tsv","snp-id=SNP","pval=P","ncol=N","--bfile",o.bfile,"--gene-annot","magma.step1.genes.annot","--out","magma.step2"],d,"genes.run.log")
            run([o.magma,"--gene-results","magma.step2.genes.raw","--set-annot",o.scratch/"regional.set-annot","--out","magma"],d,"sets.run.log")
        finally:
            (d/"trait.tsv").unlink(missing_ok=True)
        return factor,sha(trait)
    with ThreadPoolExecutor(max_workers=2) as pool:
        sources["factor_input_sha256"]=dict(pool.map(one,FACTORS))
    with (o.scratch/"regional-magma-p.tsv").open("w",newline="") as output:
        w=csv.writer(output,delimiter="\t",lineterminator="\n")
        w.writerow(["trait","set","p","tested_sets"])
        for factor in FACTORS:
            tests=read_magma(prefix/factor/"magma.gsa.out")
            for row in tests:
                w.writerow([f"MDD_{factor}_Factor",row.get("FULL_NAME",row["VARIABLE"]),row["P"],len(tests)])
    sources.update(bfile_sha256={s:sha(Path(str(o.bfile)+s)) for s in (".bed",".bim",".fam")},magma_sha256=sha(o.magma))
    (o.scratch/"direct-inputs.json").write_text(json.dumps(sources,indent=2)+"\n")

def read_magma(path):
    with path.open() as f:
        clean=[x.strip() for x in f if x.strip() and not x.startswith("#")]
    header=clean[0].split()
    return [dict(zip(header,x.split(maxsplit=len(header)-1),strict=True)) for x in clean[1:]]

def replay(o):
    src=json.loads((o.scratch/"direct-inputs.json").read_bytes())
    out=o.scratch/"packaged"
    out.mkdir()
    def one(factor):
        d=out/factor
        cmd=[o.java,"-jar",o.jar,"gsa-mixer","magma","--trait1-file",o.study/"data"/f"MDD_{factor}_Factor.mixer.tsv.gz",
             "--bfile",o.bfile,"--gene-loc",o.scratch/"regional.genes.loc","--set-annot",o.scratch/"regional.set-annot","--out",d,"--magma",o.magma]
        run(cmd,out,factor+".run.log")
        raw=o.scratch/"direct"/factor
        same={}
        for name in ("magma.step1.genes.annot","magma.step2.genes.raw","magma.step2.genes.out","magma.gsa.out"):
            source=(raw/name).read_bytes()
            target=(d/"original"/name).read_bytes()
            def science(rawbytes):return [s for s in rawbytes.splitlines() if s and not s.startswith(b"#")]
            if science(source)!=science(target): raise AssertionError(f"{factor} {name} scientific output differs")
            same[name]=dict(direct_sha256=sha(raw/name),packaged_sha256=sha(d/"original"/name),
                            exact_file=source==target,noncomment_lines=len(science(source)),noncomment_bytes_exact=True)
        genes=read_magma(raw/"magma.step2.genes.out")
        sets=read_magma(raw/"magma.gsa.out")
        project=rows(d/"results.tsv")
        assert project==sets and len(project)==3
        return factor,dict(gene_tests=len(genes),set_tests=len(sets),sets=sets,compared=same,status=json.loads((d/"analysis-status.json").read_bytes()))
    with ThreadPoolExecutor(max_workers=2) as pool:
        result=dict(pool.map(one,FACTORS))
    report=dict(status="PASS",jar_sha256=sha(o.jar),original_inputs=src,reportable_comparison="Four released factor GWAS on the 503-person European tutorial reference, chromosomes 21–22. Public GOA memberships and regional competition against every gene with a usable SNP. The paper's genome-wide hypothesis family was not rerun.",
                factor_results=result,competitive_tests=sum(v["set_tests"] for v in result.values()),gene_tests=sum(v["gene_tests"] for v in result.values()),
                significant_in_three_test_regional_family={f:sum(float(x["P"])<0.05/3 for x in r["sets"]) for f,r in result.items()})
    o.report.write_text(json.dumps(report,indent=2)+"\n")

def retain(o):
    o.retain_dir.mkdir(parents=True,exist_ok=False)
    files=[o.scratch/x for x in ("regional.genes.loc","regional.set-annot","direct-inputs.json","regional-magma-p.tsv")]
    for factor in FACTORS:
        for base in (o.scratch/"direct"/factor,o.scratch/"packaged"/factor/"original"):
            files.extend(base/n for n in ("magma.step1.genes.annot","magma.step2.genes.raw","magma.step2.genes.out","magma.gsa.out"))
        p=o.scratch/"packaged"/factor
        files.extend(p/n for n in ("analysis-status.json","results.tsv","manifest.yaml"))
    records={}
    for p in files:
        name=p.relative_to(o.scratch)
        gz=o.retain_dir/(str(name)+".gz")
        gz.parent.mkdir(parents=True,exist_ok=True)
        with p.open("rb") as s,gzip.open(gz,"wb",compresslevel=6) as dest:
            shutil.copyfileobj(s,dest)
        with gzip.open(gz,"rb") as src:
            full=hashlib.file_digest(src,"sha256").hexdigest()
        if full!=sha(p):raise ValueError(name)
        records[str(name)]=dict(source_bytes=p.stat().st_size,source_sha256=full,compressed_bytes=gz.stat().st_size,compressed_sha256=sha(gz))
    result=dict(status="PASS",directory=str(o.retain_dir),verified_files=len(records),compressed_bytes=sum(x["compressed_bytes"] for x in records.values()),files=records,
                restore="Decompress the named private gzip and verify original SHA-256 before use.")
    with (o.retain_dir/"INVENTORY.json").open("x") as private:
        json.dump(result,private,indent=2)
        private.write("\n")
    public=dict(status="PASS",scope="Private four-factor study outputs and input provenance",
                verified_files=len(records),compressed_bytes=result["compressed_bytes"],
                source_bytes=sum(x["source_bytes"] for x in records.values()),full_readback_verified=True)
    o.report.write_text(json.dumps(public,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["direct","replay","retain"])
    for name in ("scratch","study","bfile","magma","jar","report","retain-dir"):
        p.add_argument("--"+name,type=Path,required=name=="scratch")
    p.add_argument("--java",default="java")
    args=p.parse_args()
    {"direct":direct,"replay":replay,"retain":retain}[args.phase](args)
