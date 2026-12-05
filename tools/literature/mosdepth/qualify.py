"""Compare released mosdepth executables with the normal OmicsMatic CLI on public controls."""
import argparse
from dataclasses import dataclass
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess

from setup_runtime import ASSETS, COMMITS, checked, probe

VERSIONS = tuple(COMMITS)
COLO = "Colo829-18_S3-sort.bam"
TABLES = ("per-base", "regions", "thresholds")


@dataclass(frozen=True)
class Case:
    name: str
    alignment: str
    versions: tuple = VERSIONS
    bed: str = ""
    chrom: str = ""
    window: int = 0
    median: bool = False
    per_base: bool = True
    fast: bool = False
    mapq: int = 0
    exclude: int = 1796
    include: int = 0
    thresholds: tuple = ()
    threads: int = 1
    reference: str = ""


CASES = (
    Case("authors-chr1-overlap", "overlapping-pairs.bam"),
    Case("authors-MT-overlap", "ovl.bam", chrom="MT"),
    Case("authors-MT-fast", "ovl.bam", chrom="MT", fast=True),
    Case("authors-chr22-mates", "full-fragment-pairs.bam"),
    Case("generic-default", "generic.bam", bed="generic.bed", thresholds=(0,1,2,4)),
    Case("generic-fast", "generic.bam", bed="generic.bed", fast=True, thresholds=(0,1,2,4)),
    Case("generic-no-exclusions", "generic.bam", bed="generic.bed", exclude=0, thresholds=(0,1,2,4)),
    Case("generic-quality-and-include-any", "generic.bam", bed="generic.bed", mapq=25, include=2050,
         thresholds=(0,1,2,4)),
    Case("generic-lower-median", "generic.bam", bed="generic.bed", median=True, thresholds=(0,1,2,4)),
    Case("generic-deep-median", "deep.bam", bed="deep.bed", median=True, thresholds=(65535,65536,65537)),
    Case("P036-options-Colo829", COLO, ("0.3.5",), bed="colo.bed"),
    Case("P214-options-MT", "ovl.bam", ("0.3.11",), chrom="MT", window=500, median=True,
         per_base=False, threads=3),
    Case("P216-options-generic-CRAM", "generic.cram", ("0.3.3",), bed="generic.bed", median=True,
         per_base=False, threads=4, reference="generic.fa"),
)


def run(argv, prefix):
    with prefix.with_suffix(".stdout").open("xb") as out, prefix.with_suffix(".stderr").open("xb") as err:
        env = {k:v for k,v in os.environ.items() if not k.startswith("MOSDEPTH_")}
        subprocess.run(argv, stdout=out, stderr=err, check=True, env=env, timeout=300)


def setup(work):
    work.mkdir(exist_ok=False, parents=True)
    records = []
    def add(name, flag, chrom, pos, mapq, cigar, length, mate="*", mate_pos=0, insert=0):
        records.append([name, flag, chrom, pos, mapq, cigar, mate, mate_pos, insert, "A"*length, "I"*length])
    header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctrlA\tLN:1111\n@SQ\tSN:filtered\tLN:13\n@SQ\tSN:empty\tLN:11\n"
    add("ordinary",0,"ctrlA",1,60,"4M",4)
    add("split-pair",99,"ctrlA",10,60,"5M2D6M",11,"=",15,19)
    add("split-pair",147,"ctrlA",15,60,"4M3N7M",11,"=",10,-19)
    add("clipped",0,"ctrlA",33,60,"2H2S3=1X1I3M1P1S",11)
    add("low",0,"ctrlA",41,3,"4M",4)
    add("duplicate",1024,"ctrlA",46,60,"4M",4)
    add("qc-fail",512,"ctrlA",46,60,"4M",4)
    add("secondary",256,"ctrlA",46,60,"4M",4)
    add("supplementary",2048,"ctrlA",48,60,"4M",4)
    add("same-start",99,"ctrlA",60,60,"7M",7,"=",60,7)
    add("same-start",147,"ctrlA",60,60,"7M",7,"=",60,-7)
    add("last",0,"ctrlA",1111,60,"1M",1)
    add("only-duplicate",1024,"filtered",1,60,"6M",6)
    add("no-placement",4,"*",0,0,"*",1)
    sam = work/"generic.sam"
    sam.write_text(header+"".join("\t".join(map(str,r))+"\n" for r in records))
    fasta = work/"generic.fa"
    fasta.write_text(">ctrlA\n"+"A"*1111+"\n>filtered\n"+"A"*13+"\n>empty\n"+"A"*11+"\n")
    subprocess.run(["samtools","faidx",fasta], check=True)
    bam, cram = work/"generic.bam",work/"generic.cram"
    subprocess.run(["samtools","view","-b","-o",bam,sam], check=True)
    subprocess.run(["samtools","index",bam], check=True)
    subprocess.run(["samtools","view","-C","-T",fasta,"-o",cram,bam], check=True)
    subprocess.run(["samtools","index",cram], check=True)
    (work/"generic.bed").write_text("ctrlA\t0\t8\teven-tie\nctrlA\t4\t4\tempty-width\n"
        "ctrlA\t9\t31\tsplit-pair\nctrlA\t32\t53\toperations-and-flags\nctrlA\t59\t66\tsame-start\n"
        "ctrlA\t1109\t1111\tend\nfiltered\t1\t6\tfiltered-site\nempty\t0\t7\tuntouched-site\n")
    (work/"colo.bed").write_text("chr1\t9922\t10122\tupstream-simple\nchr1\t755917\t756517\tupstream-paired\n"
                                 "chr1\t933866\t934466\tupstream-amplicon\n")
    deep = work/"deep.sam"
    with deep.open("x") as dst:
        dst.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctrlDepth\tLN:2\n")
        for row in range(65536):
            dst.write(f"r{row}\t0\tctrlDepth\t1\t60\t1M\t*\t0\t0\tA\tI\n")
    subprocess.run(["samtools","view","-b","-o",work/"deep.bam",deep],check=True)
    subprocess.run(["samtools","index",work/"deep.bam"],check=True)
    (work/"deep.bed").write_text("ctrlDepth\t0\t1\tdeep\n")


def path_for(name, source, work):
    return work/name if (work/name).is_file() else source/name


def direct(exe, version, case, source, work, target):
    cmd = [exe, "-t", str(case.threads)]
    if case.chrom: cmd += ["-c",case.chrom]
    if case.fast: cmd += ["--fast-mode"]
    if not case.per_base: cmd += ["-n"]
    if case.median: cmd += ["-m"]
    if case.bed: cmd += ["--by",work/case.bed]
    if case.window: cmd += ["--by",str(case.window)]
    if case.reference: cmd += ["--fasta",work/case.reference]
    if case.mapq: cmd += ["-Q",str(case.mapq)]
    if case.exclude != 1796: cmd += ["-F",str(case.exclude)]
    if case.include: cmd += ["-i",str(case.include)]
    if case.thresholds: cmd += ["--thresholds",",".join(map(str,case.thresholds))]
    run([*cmd,target/"original",path_for(case.alignment,source,work)],target/"source")


def native(jar, version, case, source, work, target):
    cmd = ["java","-Xmx2g","-jar",jar,"mosdepth","coverage","--version",version,
           "--bam",path_for(case.alignment,source,work),"--out",target/"run",
           "--per-base",str(case.per_base).lower()]
    if case.chrom: cmd += ["--chrom",case.chrom]
    if case.fast: cmd += ["--fast-mode","true"]
    if case.median: cmd += ["--stat","median"]
    if case.bed: cmd += ["--bed",work/case.bed]
    if case.window: cmd += ["--window",str(case.window)]
    if case.reference: cmd += ["--reference",work/case.reference]
    if case.mapq: cmd += ["--mapq",str(case.mapq)]
    if case.exclude != 1796: cmd += ["--exclude-flags",str(case.exclude)]
    if case.include: cmd += ["--include-flags",str(case.include)]
    if case.thresholds: cmd += ["--thresholds",",".join(map(str,case.thresholds))]
    run(cmd,target/"native")


def data_text(path):
    return gzip.open(path,"rb").read()


def test_oracles(case, version, target):
    def contents(kind):
        return data_text(target/("original."+kind+".bed.gz")).decode().splitlines()
    if case.name=="authors-chr1-overlap":
        assert contents("per-base")==["1\t0\t565173\t0","1\t565173\t565253\t1","1\t565253\t249250621\t0"]
    if case.name=="authors-MT-overlap":
        assert contents("per-base")==["MT\t0\t80\t1","MT\t80\t16569\t0"]
    if case.name=="authors-MT-fast":
        assert contents("per-base")==["MT\t0\t6\t1","MT\t6\t42\t2","MT\t42\t80\t1","MT\t80\t16569\t0"]
    if case.name=="generic-default":
        lines=contents("per-base")
        assert ("empty\t0\t11\t0" in lines)==(version=="0.3.11")
        assert "filtered\t0\t13\t0" in lines
        assert "empty\t0\t7\tuntouched-site\t0\t0\t0\t0" in contents("thresholds")
        assert "filtered\t1\t6\tfiltered-site\t5\t0\t0\t0" in contents("thresholds")
        assert "ctrlA\t0\t8\teven-tie\t0.50" in contents("regions")
        assert "ctrlA\t4\t4\tempty-width\t0.00" in contents("regions")
    if case.name=="generic-lower-median":
        assert "ctrlA\t0\t8\teven-tie\t0.00" in contents("regions")
    if case.name=="generic-deep-median":
        assert contents("regions")==["ctrlDepth\t0\t1\tdeep\t65535.00"]
        assert contents("per-base")==["ctrlDepth\t0\t1\t65536","ctrlDepth\t1\t2\t0"]
        assert contents("thresholds")[-1]=="ctrlDepth\t0\t1\tdeep\t1\t1\t0"


def compare(case, version, original, dest):
    expected, result = {}, {}
    metadata = json.loads((dest/"run/results/run.json").read_text())
    if metadata["version"] != version:
        raise ValueError("Unexpected release in the packaged manifest")
    if (dest/"run/WARNINGS.md").exists() or (original/"source.stderr").stat().st_size != 0:
        raise ValueError("Review the original or packaged warning before admitting this software control: "+case.name)
    active = {"per-base":case.per_base,"regions":bool(case.window or case.bed),"thresholds":bool(case.thresholds)}
    for k in TABLES:
        left,right = original/("original."+k+".bed.gz"),dest/"run/results"/(k+".bed.gz")
        if left.exists()!=active[k] or right.exists()!=active[k]:
            raise ValueError(f"Unexpected presence of {k} in {case.name}: original={left.exists()}, packaged={right.exists()}")
        if not active[k]: continue
        a,b=data_text(left),data_text(right)
        lines_a,lines_b=a.splitlines(),b.splitlines()
        eq=a==b
        mismatches=sum(x!=y for x,y in zip(lines_a,lines_b))+abs(len(lines_a)-len(lines_b))
        expected[k]=eq
        result[k]={"source_lines":len(lines_a),"packaged_lines":len(lines_b),"different_ordered_lines":mismatches,
                   "decompressed_bytes_equal":eq}
    return {"tables":result,"all_expected_tables_exact":all(expected.values())}


def main(args):
    if not __debug__:
        raise ValueError("Run with Python assertions enabled.")
    work,src=args.work.resolve(),args.source.resolve()
    if args.action=="original":
        setup(work)
    for k,v in ASSETS.items(): checked(src/k,v)
    prior=json.loads(args.vardict_receipt.read_text())["original_public_files"]
    for k in [COLO,COLO+".bai"]: checked(src/k,prior[k])
    if args.action!="original":
        if not args.jar or not args.report: raise ValueError("Supply --jar and --report")
        jar=args.jar.resolve()
        with jar.open("rb") as f: jar_sha=hashlib.file_digest(f,"sha256").hexdigest()
        dest=work/("packaged-"+jar_sha[:16])
        if args.action=="packaged":
            dest.mkdir()
    results={}
    for version in VERSIONS:
        home=args.runtimes/version
        probe(home,version)
        results[version]={}
        for case in CASES:
            if version not in case.versions: continue
            orig=work/"original"/version/case.name
            if args.action=="original":
                orig.mkdir(parents=True)
                direct(home/"bin/mosdepth",version,case,src,work,orig)
                test_oracles(case,version,orig)
            else:
                out=dest/version/case.name
                if args.action=="packaged":
                    out.mkdir(parents=True)
                    native(jar,version,case,src,work,out)
                results[version][case.name]=compare(case,version,orig,out)
    if args.action!="original":
        exact=all(row["all_expected_tables_exact"] for vers in results.values() for row in vers.values())
        table_set=[tables for cases in results.values() for case in cases.values() for tables in case["tables"].values()]
        report=dict(jar_sha256=jar_sha,source_commits=COMMITS,paired_cases=sum(map(len,results.values())),
                    compared_tables=len(table_set),source_table_lines=sum(t["source_lines"] for t in table_set),
                    controls_with_warnings=0,
                    all_expected_tables_exact=exact,per_release=results,
                    scope="Public source software fixtures and constructed generic alignments. Published paper options applied to controls.")
        args.report.write_text(json.dumps(report,indent=2)+"\n")
        if not exact: raise ValueError("One or more ordered tables differ. Review the recorded diagnostic counts.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["original","packaged","verify-existing"])
    p.add_argument("source",type=Path)
    p.add_argument("work",type=Path)
    p.add_argument("--jar",type=Path)
    p.add_argument("--report",type=Path)
    p.add_argument("--runtimes",type=Path,default=Path.home()/".local/opt/omicsmatic/mosdepth")
    p.add_argument("--vardict-receipt",type=Path,
                   default=Path(__file__).resolve().parents[3]/"docs/literature/vardict/REFERENCE-GCS.json")
    main(p.parse_args())
