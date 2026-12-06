"""Original parameter fit, independent genotype validation and filter sensitivity on selected study reads."""
import argparse
from collections import Counter
import csv
from itertools import zip_longest
import json
from pathlib import Path
import re
import subprocess


REGION = "22:35000001-35200000"


def run(cmd, output=None):
    with (output.open("wb") if output else open("/dev/null", "wb")) as stream:
        subprocess.run([str(x) for x in cmd], stdout=stream, check=True)


def regional_bam(args):
    paths = []
    for i, source in enumerate(args.bam):
        subset = args.out / f"region-{i}.bam"
        options = ["-q", "25", "-F", "3844"]
        if args.study == "P025":
            options.extend(["-e", "length(seq)>=35"])
        run(["samtools", "view", "--no-PG", "-b", *options, "-o", subset, source, REGION])
        paths.append(subset)
    merged = args.out / "selected.bam"
    run(["samtools", "merge", "--no-PG", "-o", merged, *paths])
    run(["samtools", "index", merged])
    tags = Counter()
    with subprocess.Popen(["samtools", "view", merged], stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            fields = line.rstrip().split("\t")
            tags.update([next((t[5:] for t in fields[11:] if t.startswith("RG:Z:")), "")])
        assert proc.wait() == 0
    assert sum(tags.values()) > 0
    return merged, tags


def nonheader(path):
    with path.open() as stream:
        for line in stream:
            if not line.startswith("#"):
                yield line.rstrip("\n")


def compare_calls(a, b):
    counts = Counter()
    maximum = 0.0
    for left, right in zip_longest(nonheader(a), nonheader(b)):
        assert left is not None and right is not None
        counts["sites"] += 1
        counts["raw_record_exact"] += left == right
        l, r = left.split("\t"), right.split("\t")
        assert l[:5] == r[:5] and l[6:9] == r[6:9]
        dl, dr = (dict(zip(row[8].split(":"), row[9].split(":"))) for row in (l, r))
        for name in ("GT", "DP", "A", "C", "G", "T", "AD"):
            if name in dl:
                counts[name + "_exact"] += dl[name] == dr[name]
                assert dl[name] == dr[name], name
        for x, y in [(l[5], r[5])] + [(dl[k], dr[k]) for k in dl if k not in {"GT","DP","A","C","G","T","AD"}]:
            if x == y:
                continue
            left_values, right_values = x.split(","), y.split(",")
            assert len(left_values) == len(right_values)
            for u, v in zip(left_values, right_values):
                maximum = max(maximum, abs(float(u)-float(v)))
    assert counts["sites"] and counts["sites"] == counts["GT_exact"] == counts["DP_exact"]
    return {**counts, "max_abs_displayed_numeric_difference": maximum}


def validate_filter(args, source, bed, field, minimum, maximum, qmin):
    out = args.out / ("filter-" + field.replace("/", "_"))
    extra = ["--max-depth", str(maximum)] if maximum is not None else []
    run(["java","-Xmx2g","-jar",args.jar,"snpad","filter-calls","--vcf",source,
         "--mappable-bed",bed,"--depth-field","FORMAT/DP","--min-depth",minimum,*extra,
         "--quality-field",field,"--min-quality",qmin,"--out",out])
    kept = out / "filtered.vcf"
    expr = f'FORMAT/DP>={minimum} && {"QUAL" if field=="QUAL" else "FORMAT/GQ"}>={qmin}'
    if maximum is not None:
        expr += f" && FORMAT/DP<={maximum}"
    with subprocess.Popen(["bcftools","view","-H","-T",str(bed),"-i",expr,str(source)],
                          text=True,stdout=subprocess.PIPE) as proc:
        native = nonheader(kept)
        counts = Counter()
        for upstream, java in zip_longest(proc.stdout, native):
            assert java is not None and upstream is not None
            a, b = upstream.rstrip().split("\t"), java.split("\t")
            assert a[:5] == b[:5] and a[6:9] == b[6:9] and float(a[5]) == float(b[5])
            va, vb = [dict(zip(t[8].split(":"),t[9].split(":"))) for t in (a,b)]
            assert va["GT"] == vb["GT"] and va["DP"] == vb["DP"]
            counts["retained"] += 1
            alleles = re.split("[/|]", va["GT"])
            if len(alleles)==2 and "." not in alleles:
                counts["called_diploid"]+=1
                counts["heterozygous"]+=alleles[0]!=alleles[1]
        assert proc.wait() == 0
    summary = args.out / ("summary-" + field.replace("/", "_"))
    run(["java","-jar",args.jar,"snpad","heterozygosity","--vcf",kept,"--out",summary])
    with (summary/"heterozygosity.tsv").open() as stream:
        whole = next(r for r in csv.DictReader(stream,delimiter="\t") if r["scope"]=="all")
    assert int(whole["called_diploid"]) == counts["called_diploid"]
    assert int(whole["heterozygous"]) == counts["heterozygous"]
    return dict(quality_field=field,min_depth=minimum,max_depth=maximum,min_quality=qmin,
                selected_rows_match_bcftools=True,native_summary_matches=True,**counts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","runtime","reference","mappable-bed","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--bam", action="append",required=True,type=Path)
    parser.add_argument("--study",choices=["P025","P045"],required=True)
    parser.add_argument("--cpus",type=int,default=3)
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False, mode=0o700)
    merged, tags = regional_bam(args)
    sites = args.out/"sites.snpAD"
    original = args.runtime
    common = ["-f",args.reference,"-r",REGION,"-i",str(merged)+".bai","-s","15","-Q","25","-q","30"]
    if args.study=="P045" and set(tags)=={"dr","blunt"}:
        for name,offset in [("blunt","0"),("dr","31")]:
            run([original/"Bam2snpAD",*common,"-R",name,"-o",offset,merged],args.out/(name+".dat"))
        run([original/"snpADjoin",args.out/"blunt.dat",args.out/"dr.dat"],sites)
        groups="Original named untreated and treated groups with offset 31."
    else:
        run([original/"Bam2snpAD",*common,merged],sites)
        groups="One set of 31 relative-end profiles across the provided alignments."
    priors,errors=args.out/"priors.txt",args.out/"errors.txt"
    run([original/"snpAD","-c",args.cpus,"-o",priors,"-O",errors,sites],args.out/"fit.log")
    vcf=args.out/"original.vcf"
    prior_string=",".join(re.split(r"[,\s]+",priors.read_text().strip()))
    run([original/"snpADCall","-e",errors,"-p",prior_string,"-N","study",sites],vcf)
    native=args.out/"native"
    run(["java","-Xmx3g","-jar",args.jar,"snpad","call","--input",sites,"--errors",errors,
         "--priors",priors,"--name","study","--out",native])
    calls=compare_calls(vcf,native/"calls.vcf")
    if args.study=="P045":
        filters=[validate_filter(args,vcf,args.mappable_bed,field,4,None,30) for field in ["QUAL","FORMAT/GQ"]]
    else:
        window=args.out/"window.bed"
        window.write_text("22\t35000000\t35200000\n")
        filters=[validate_filter(args,vcf,window,"QUAL",10,50,0)]
    receipt=dict(study=args.study,source_runs=len(args.bam),region=REGION,selected_alignments=sum(tags.values()),
                 distinct_merged_read_groups=len(tags),profile_handling=groups,caller=calls,filters=filters,
                 exact_historical_chromosome_fit=False)
    (args.out/"regional.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    main()
