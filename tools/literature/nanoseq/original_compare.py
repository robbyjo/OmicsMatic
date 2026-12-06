"""Verify complete NanoSeq original and packaged results; write only aggregate measurements."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess


def read_lines(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return f.read().splitlines()


def digest(lines):
    return hashlib.sha256("".join(row + "\n" for row in lines).encode()).hexdigest()


def check(value, message):
    if not value:
        raise ValueError(message)


def compare_rows(original, packaged, name, unordered=False):
    left = sorted(original) if unordered else original
    right = sorted(packaged) if unordered else packaged
    check(left == right, f"{name} differs: {len(left)} original versus {len(right)} packaged rows")
    return dict(rows=len(left), complete_rows_equal=True, same_sequence=original == packaged,
                canonical_sha256=digest(left))


def body(path):
    return [x for x in read_lines(path) if x and not x.startswith("#")]


def numeric_table(left, right):
    a, b = read_lines(left), read_lines(right)
    check(a[0] == b[0] and len(a) == len(b), f"Table dimensions or headers differ: {left.name}")
    err = 0
    missing = fields = 0
    for u, v in zip(a[1:], b[1:]):
        u, v = u.split("\t"), v.split("\t")
        check(len(u) == len(v) and u[0] == v[0], f"Row labels/width differ: {left.name}")
        for original, packaged in zip(u[1:], v[1:]):
            if original == "NA" or packaged == "NA":
                check(original == packaged, "Missing-value mismatch")
                missing += 1
            else:
                x, y = float(original), float(packaged)
                check(math.isclose(x, y, abs_tol=2e-13, rel_tol=2e-13), f"{left.name}: {x} vs {y}")
                err = max(err, abs(x-y))
            fields += 1
    return dict(rows=len(a)-1, numeric_fields=fields, missing=missing, max_abs_error=err,
                tolerance_relative_and_absolute=2e-13, all_labels_and_values_equal=True)


def bam(path):
    raw = subprocess.check_output(["samtools","view","--no-PG","-h",str(path)],text=True)
    return [x for x in raw.splitlines() if not x.startswith("@PG\t")]


def vcf(left, right, indexed=False):
    def header(f):
        return [line for line in read_lines(f) if line.startswith("#") and not line.startswith("##reference=file:")]
    compare_rows(header(left), header(right), "VCF headers apart from reference FASTA filename")
    a, b = body(left), body(right)
    r = compare_rows(a,b,"full VCF including INFO/FORMAT/sample",True)
    r["unique_alleles"] = len({tuple(x.split("\t")[i] for i in (0,1,3,4)) for x in a})
    r["pass"] = sum(x.split("\t")[6] == "PASS" for x in a)
    if indexed:
        for path, rows in ((left,a),(right,b)):
            region = subprocess.check_output(["bcftools","view","-H","-r","1:1000000-1005001",str(path)],text=True)
            check(Counter(region.splitlines()) == Counter(rows), "Regional indexed query lost or changed a VCF record")
        r["tabix_region_all_records_equal"] = True
    return r


def efficiency(real, q, prefix):
    original = dict(row.split("\t") for row in body(real/(prefix+".tsv")))
    calculated = dict(row.split("\t") for row in body(q/"efficiency.tsv"))
    check(set(original) - set(calculated) == {"GC_BOTH","GC_SINGLE"} and set(calculated) <= set(original),
          "Unexpected efficiency scope")
    for k,y in calculated.items():
        check(math.isclose(float(original[k]),float(y),rel_tol=2e-12,abs_tol=2e-12),f"Efficiency discrepancy {k}")
    bundles = compare_rows(body(real/(prefix+".RBs")), body(q/"bundles.tsv"), "read-bundle counts",True)
    return dict(stable_metrics={k:float(x) for k,x in original.items() if k in calculated},
                all_stable_metrics_equal=True, bundles=bundles, original_only=["GC_BOTH","GC_SINGLE","PDF"])


def compare_case(label, d, q, test):
    genuine = label == "genuine"
    post = d/"gather/tmpNanoSeq/post"
    sites = d/"table.bed.gz"
    if genuine and not sites.exists():
        sites = test/"table.test.bed.gz"
    r = {}
    a, b = body(sites), body(q/"site/sites.bed.gz")
    r["sites"] = compare_rows(a,b,"site matrix")
    check(len({len(x.split("\t")) for x in a})==1 and a, "Inconsistent site schema")
    r["sites"]["fields_per_row"]=len(a[0].split("\t"))
    def site_headers(path):
        import re
        def normalize(line):
            line = re.sub(r"(intervals added from )\S+",r"\1<MASK>",line)
            return re.sub(r"^(# (?:Bulk BAM|Duplex BAM|SNP BED|Mask BED|Reference FASTA) file:)\s+.*",r"\1 <FILE>",line)
        return [normalize(s) for s in read_lines(path) if s.startswith("#")]
    check(site_headers(sites)==site_headers(q/"site/sites.bed.gz"),"DSA field schema/mask metadata differs")
    a, b = body(d/"calls.var"),body(q/"sub/variants.var")
    r["variants"]=compare_rows(a,b,"all substitution caller records")
    r["variants"]["record_types"]=dict(Counter(s.split("\t")[0] for s in a))
    r["coverage"]=compare_rows(body(d/"cov.bed.gz"),body(q/"sub/coverage.bed.gz"),"coverage")
    pre="original" if genuine else "truth"
    candidate=d/("candidate.bed.gz" if genuine else "candidates.bed.gz")
    r["indels"]=dict(candidates=compare_rows(body(candidate),body(q/"indel/candidate.bed.gz"),"indel candidates",True),
                     calls=vcf(d/(pre+".vcf.gz"),q/"indel/indels.vcf.gz"),
                     filtered=vcf(d/(pre+".filtered.vcf.gz"),q/"indel/indels.filtered.vcf.gz",True))
    csvs=sorted(x.name for x in post.glob("*.csv"))
    check(len(csvs)==7 and set(csvs)=={x.name for x in (q/"collect").glob("*.csv")},"CSV set is incomplete")
    r["collection"]={}
    for name in csvs:
        cp=compare_rows(read_lines(post/name),read_lines(q/"collect"/name),name)
        cp["data_rows"]=cp["rows"]-1
        cp["byte_identical"]=(post/name).read_bytes()==(q/"collect"/name).read_bytes()
        r["collection"][name]=cp
    with (post/"variants.csv").open() as f:
        records=list(csv.DictReader(f))
    loci={(row["chrom"],row["chromStart"],row["pyrsub"]) for row in records}
    expected=0 if genuine else 7
    check(len(records)==expected and len(loci)==(0 if genuine else 1),"Known substitution count is incorrect")
    if loci:check(next(iter(loci))[0:2]==("1","1002239"),"Constructed substitution not recovered at specified base")
    check(r["indels"]["filtered"]["pass"]==expected,"Known final deletion count differs")
    if expected:
        for row in body(q/"indel/indels.filtered.vcf.gz"):
            f=row.split("\t")
            check((f[0],f[1],f[3],f[4])==("1","1002209","GA","G"),"Constructed deletion identity mismatch")
    r["variants"]["unique_substitution_loci"]=len(loci)
    r["burden"]={}
    names=["mut_burden.tsv","obs_burdens.pre_vs_post_masking.tsv"]
    if not genuine:names+=["trint_counts_and_ratio2genome.tsv","trint_subs_obs_corrected.tsv"]
    check({x.name for x in (q/"burden").glob("*.tsv") }==set(names),"Unexpected output burden tables")
    for name in names:r["burden"][name]=numeric_table(post/("original."+name),q/"burden"/name)
    rows=read_lines(post/"original.mut_burden.tsv")
    r["observed_burden"]=dict(zip(["events","opportunities","burden","lower","upper"],map(float,rows[1].split("\t")[1:])))
    r["corrected_burden"]=dict(zip(["events","opportunities","burden","lower","upper"],[None if x=="NA" else float(x) for x in rows[2].split("\t")[1:]]))
    r["status"]={}
    for op in ("site","sub","indel","collect","burden"):
        status=json.loads((q/op/"analysis-status.json").read_text())
        check(status["exit_code"]==0,op+" returned nonzero")
        warning=(q/op/"WARNINGS.md").exists()
        check(warning==(status["status"]=="completed-with-warnings"),"Warning/status mismatch")
        r["status"][op]={"exit":0,"warnings_file":warning}
        if genuine and op!="site":check(warning,"Unreported empty result in "+op)
    return r


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("test","work","qualified","jar","out"):
        p.add_argument("--"+name,type=Path,required=True)
    args=p.parse_args(); w,q,test=args.work,args.qualified,args.test
    result=dict(status="PASS",source_version="3.5.5",jar_sha256=hashlib.file_digest(args.jar.open("rb"),"sha256").hexdigest())
    result["cases"]={key:compare_case(key,w/path,q/path,test) for key,path in [("genuine","real"),("constructed","positive")]}
    result["bundle_bams"]={}
    for op,expected in [("tagged","post.bam"),("sampled","duplex.neat.bam")]:
        reference=bam(test/expected)
        pr=compare_rows(reference,bam(q/op/"bundles.bam"),"original alignment and header in source order")
        pr["alignment_records"]=sum(not x.startswith("@") for x in reference)
        result["bundle_bams"][op]=pr
    result["efficiency"]={case:efficiency(w/"real",q/case,old) for case,old in [("efficiency","genuine-eff"),("panel","genuine-panel")]}
    result["limits"]=["The original open human example contains no called substitutions or indels.",
                      "Positive alleles are computationally constructed and seven observations per site are repeated read-bundle support.",
                      "VCF comparisons retain complete records, multiplicities and genotypes; independent Perl hash iteration changes ordering of bundles at a shared position.",
                      "DSA mask-path and VCF reference-path text may differ across staging. BAM @PG follows the upstream exclusion.",
                      "Randomized GC estimates and the R plotting PDFs are outside the native efficiency scope."]
    with args.out.open("x") as f:json.dump(result,f,indent=2,allow_nan=False);f.write("\n")


if __name__=="__main__":main()
