"""Exercise the published CLI on the pinned Broad 1000 Genomes inputs from REFERENCE-GCS.json."""
import argparse
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import subprocess as sp


def run(cmd, log, expected=0):
    with log.open("wb") as stream:
        status=sp.run([str(s) for s in cmd],stdout=stream,stderr=sp.STDOUT).returncode
    if status!=expected:
        raise RuntimeError(f"{log} returned {status}, expected {expected}. {log.read_text()[-1500:]}")


def prep(inputs, dst):
    dst.mkdir()
    ref=dst/"b37.fa"
    with gzip.open(inputs/"b37-20-21.fa.gz","rb") as reader, ref.open("xb") as out:
        shutil.copyfileobj(reader,out)
    sp.run(["samtools","faidx",ref],check=True)
    with (dst/"b37.dict").open("wb") as out:sp.run(["samtools","dict",ref],stdout=out,check=True)
    # The Broad chromosome slice has five mapped mates on omitted contigs:
    # RNEXT is "*" while PNEXT is nonzero. Preserve them in the source bundle.
    original=sp.check_output(["samtools","view","--no-PG","-h",inputs/"NA12878.bam"]).splitlines(keepends=True)
    retained=[]; rejected=[]
    for line in original:
        if not line.startswith(b"@"):
            fields=line.split(b"\t")
            if fields[6]==b"*" and int(fields[7])!=0:
                rejected.append(fields[0].decode())
                continue
        retained.append(line)
    assert len(rejected)==5
    (dst/"excluded-invalid-mates.txt").write_text("\n".join(rejected)+"\n")
    sp.run(["samtools","view","--no-PG","-b","-o",dst/"NA12878.bam","-"],input=b"".join(retained),check=True)
    sp.run(["samtools","index",dst/"NA12878.bam"],check=True)
    for name in ["dbSNP138.vcf","NA12878.g.vcf","NA12891.g.vcf","NA12892.g.vcf"]:
        src=inputs/name; plain=dst/name
        with src.open() as reader,plain.open("x") as out:
            for line in reader:
                if line.startswith("##contig=<") and not line.startswith(("##contig=<ID=20,","##contig=<ID=21,")):continue
                if not line.startswith("#"):assert line.split("\t",1)[0] in ("20","21")
                out.write(line)
        assert records(src)==records(plain)
        with (dst/(name+".gz")).open("xb") as out:sp.run(["bgzip","-c",plain],stdout=out,check=True)
        sp.run(["tabix","-p","vcf",dst/(name+".gz")],check=True)
    (dst/"samples.txt").write_text("NA12878.g.vcf.gz\nNA12891.g.vcf.gz\nNA12892.g.vcf.gz\n")
    (dst/"sites.txt").write_text("dbSNP138.vcf.gz\n")


def records(path):
    return [s.rstrip("\n") for s in path.open() if not s.startswith("#")]


def metrics(bundle):
    return dict(s.rstrip("\n").split("\t") for s in (bundle/"results.tsv").read_text().splitlines()[1:])


def model(path):
    text=path.read_text()
    return text[text.index("#:GATKTable:Quantized:"):].splitlines()


def sam(path):
    return sp.check_output(["samtools","view","--no-PG",path]).splitlines()


def compare_cohort_outputs(database,combined):
    def sites(vcf):
        result={}
        for line in records(vcf):
            c=line.split("\t")
            key=(c[0],c[1],c[3])
            if key in result:
                raise ValueError(f"Fixture contains multiple records at {key}")
            alleles=[c[3],*c[4].split(",")]
            i=c[8].split(":").index("GT")
            genotypes=[]
            for sample in c[9:]:
                gt=sample.split(":")[i]
                separator="|" if "|" in gt else "/"
                calls=[alleles[int(a)] if a!="." else "." for a in gt.split(separator)]
                genotypes.append(separator.join(calls if separator=="|" else sorted(calls)))
            result[key]=dict(alternates=alleles[1:],genotypes=genotypes)
        return result
    a,b=sites(database),sites(combined)
    positions=sorted(set(a)|set(b))
    differences=[dict(site=list(k),database=a.get(k),combined=b.get(k)) for k in positions if a.get(k)!=b.get(k)]
    equal=sum(k in a and k in b and a[k]["genotypes"]==b[k]["genotypes"] for k in positions)
    return dict(database_sites=len(a),combined_sites=len(b),positions_compared=len(positions),all_sample_allele_genotypes_equal=equal,
                identical_ordered_alternates_and_genotypes=len(positions)-len(differences),differences=differences)


def make_commands(runtimes,version,jar):
    java8=runtimes/"temurin8/bin/java"
    java=java8 if version=="4.0.12.0" else ("/usr/bin/java" if version=="4.7.0.0" else "/usr/lib/jvm/java-11-openjdk-amd64/bin/java")
    gatk=runtimes/version/"gatk.jar"
    return ["java","-Xmx1g","-jar",jar,"gatk-tools","--no-config","--gatk",gatk,"--gatk-version",version,"--java",java,"--memory-mb","1500"],[java,"-Xmx1500m","-XX:ParallelGCThreads=1","-jar",gatk]


def compare(version,jar,runtimes,panel,out):
    out.mkdir()
    cli,direct=make_commands(runtimes,version,jar)
    ref=panel/"b37.fa"; bam=panel/"NA12878.bam"
    def job(method,name,options,expected=0):
        p=out/name;run(cli+["--method",method,*options,"--out",p],out/(name+".log"),expected)
        if expected:assert (p/"WARNINGS.md").is_file() and not (p/"results.tsv").exists()
        return p
    def original(tool,name,options):
        run(direct+[tool,*options],out/(name+".log"))
    fit=job("bqsr-train","train",["--reference",ref,"--input",bam,"--known-sites-list",panel/"sites.txt"])
    report=out/"upstream.table"
    original("BaseRecalibrator","direct-fit",["-R",ref,"-I",bam,"--known-sites",panel/"dbSNP138.vcf.gz","-O",report])
    assert model(report)==model(fit/"recalibration.table")
    apply=job("bqsr-apply","apply",["--reference",ref,"--input",bam,"--recal-table",fit/"recalibration.table","--region","20:1000000-1001000"])
    dbam=out/"upstream.bam"
    original("ApplyBQSR","direct-apply",["-R",ref,"-I",bam,"--bqsr-recal-file",report,"-L","20:1000000-1001000","-O",dbam])
    assert sam(dbam)==sam(apply/"recalibrated.bam")
    imported=job("genomicsdb-import","import",["--reference",ref,"--inputs-list",panel/"samples.txt","--region","20:10087820-10684106","--batch-size","2"])
    # Move the complete published directory before opening it again.
    relocated=out/"relocated";imported.rename(relocated)
    legacy=[] if version=="4.0.12.0" else ["--allow-old-rms-mq","true"]
    direct_legacy=[] if version=="4.0.12.0" else ["--allow-old-rms-mapping-quality-annotation-data"]
    if version=="4.1.9.0":
        rejected=job("genotype-genomicsdb","old-mq-rejected",["--reference",ref,"--workspace",relocated,"--ploidy","2"],2)
        assert "--allow-old-rms-mq" in (rejected/"WARNINGS.md").read_text()
    final=job("genotype-genomicsdb","joint",["--reference",ref,"--workspace",relocated,"--ploidy","2",*legacy])
    upstream=out/"direct-db"
    vs=[panel/s for s in (panel/"samples.txt").read_text().splitlines()]
    original("GenomicsDBImport","direct-import",["--genomicsdb-workspace-path",upstream,"-L","20:10087820-10684106","--batch-size","2",*itertools.chain.from_iterable(("-V",v) for v in vs)])
    compared=out/"direct.vcf"
    original("GenotypeGVCFs","direct-joint",["-R",ref,"-V","gendb://"+str(upstream),"-L","20:10087820-10684106","--sample-ploidy","2","--standard-min-confidence-threshold-for-calling","30",*direct_legacy,"-O",compared])
    assert records(final/"variants.vcf")==records(compared) and records(compared)
    sample_ids=next(l.split("\t")[9:] for l in compared.read_text().splitlines() if l.startswith("#CHROM"))
    assert sample_ids==["NA12878","NA12891","NA12892"]
    filtered=job("hard-filter","hard-filter",["--input",final/"variants.vcf","--missing-policy","pass"])
    upstream_filtered=out/"direct-filter.vcf"
    expressions=["vc.isSNP() && (QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0)",
                 "vc.isIndel() && (QD < 2.0 || FS > 200.0 || ReadPosRankSum < -20.0)"]
    original("VariantFiltration","direct-filter",["-V",compared,"--filter-name","JL_SNP_HARD_FILTER","--filter-expression",expressions[0],
             "--filter-name","JL_INDEL_HARD_FILTER","--filter-expression",expressions[1],"--invalidate-previous-filters","false",
             "--missing-values-evaluate-as-failing","false","-O",upstream_filtered])
    assert records(filtered/"variants.vcf")==records(upstream_filtered)
    # Compare exact genotypes to the alternative cohort operation using a combined gVCF.
    combined=job("combine-gvcfs","combine",["--reference",ref,"--inputs-list",panel/"samples.txt"])
    joint2=job("genotype-gvcfs","combined-joint",["--reference",ref,"--input",combined/"combined.g.vcf","--ploidy","2",*legacy])
    cohort_comparison=compare_cohort_outputs(compared,joint2/"variants.vcf")
    # Exercise the study release's original HaplotypeCaller on the same BAM.
    hc=job("haplotype-call","caller",["--reference",ref,"--input",bam,"--ploidy","2","--region","20:1000000-1001000","--emit","gvcf"])
    original("HaplotypeCaller","direct-caller",["-R",ref,"-I",bam,"-L","20:1000000-1001000","-ERC","GVCF","--sample-ploidy","2","--pair-hmm-implementation","LOGLESS_CACHING","--smith-waterman","JAVA","--use-jdk-deflater","true","--use-jdk-inflater","true","--native-pair-hmm-threads","1","--min-base-quality-score","10","--standard-min-confidence-threshold-for-calling","30","-O",out/"direct.g.vcf"])
    assert records(hc/"variants.g.vcf")==records(out/"direct.g.vcf")
    rec=dict(bqsr_substitution_observations=int(metrics(fit)["substitution_observations"]),training_tables_exact=True,
             recalibrated_reads=int(metrics(apply)["output_reads"]),quality_changed_reads=int(metrics(apply)["changed_quality_reads"]),bam_records_exact=True,
             direct_joint_rows=len(records(compared)),joint_records_exact=True,samples=sample_ids,relocated_workspace=True,
             cohort_comparison=cohort_comparison,
             caller_gvcf_records=len(records(hc/"variants.g.vcf")),caller_records_exact=True,hard_filter_records_exact=True)
    assert rec["bqsr_substitution_observations"]>0 and rec["quality_changed_reads"]>0
    if version=="4.1.9.0":
        duplicates=out/"duplicates.txt";duplicates.write_text((str(panel/"NA12878.g.vcf.gz")+"\n")*2)
        job("genomicsdb-import","duplicate-rejected",["--reference",ref,"--inputs-list",duplicates,"--region","20:10087820-10684106"],2)
        # Change only the fixture's copied database after the comparisons have finished.
        (relocated/"genomicsdb/extra-control-file").write_text("added after import\n")
        job("genotype-genomicsdb","changed-db-rejected",["--reference",ref,"--workspace",relocated,"--ploidy","2"],2)
        wrong=out/"wrong-edition"
        run([s if s!=version else "4.2.2.0" for s in cli]+["--method","bqsr-train","--reference",ref,"--input",bam,"--known-sites-list",panel/"sites.txt","--out",wrong],out/"wrong-edition.log",3)
        assert (wrong/"WARNINGS.md").exists() and not (wrong/"results.tsv").exists()
        rec["failure_controls"]={"duplicate_gvcf":2,"changed_workspace":2,"wrong_edition":3,"legacy_mq_without_opt_in":2}
    (out/"result.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(version,rec,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["prepare","compare"])
    parser.add_argument("--reference",type=Path,required=True)
    parser.add_argument("--new",type=Path,required=True)
    parser.add_argument("--jar",type=Path)
    parser.add_argument("--runtimes",type=Path)
    parser.add_argument("--version")
    args=parser.parse_args()
    if args.action=="prepare":prep(args.reference.resolve(),args.new.resolve())
    else:compare(args.version,args.jar.resolve(),args.runtimes.resolve(),args.reference.resolve(),args.new.resolve())
