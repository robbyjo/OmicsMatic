"""Compare the public Shimao human BAM controls with the original executable and the packaged Java CLI."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import resource
import subprocess
from pathlib import Path

REGION = "X:5000000-154900000"
JAR_SHA = "b9ecece081ee7939dc38fc9b2145e41451cbfed5d2f262cd3625b5c177a33d3e"
FIELDS = ["MoM", "SE_MoM", "ML", "SE_ML"]
PATTERN = r"Method([12]): (old_llh|new_llh) Version: MoM:(\S+) SE\(MoM\):(\S+) ML:(\S+) SE\(ML\):(\S+)"


def digest(path, decompress=False):
    with (gzip.open(path, "rb") if decompress else path.open("rb")) as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def command(args, log, check=True):
    with log.open("xb") as stream:
        return subprocess.run(list(map(str,args)),stdout=stream,stderr=subprocess.STDOUT,check=check).returncode


def audit(bam, stage, upstream, jar):
    import pysam
    resource.setrlimit(resource.RLIMIT_CORE, (0,0))
    assert digest(jar) == JAR_SHA
    folder = stage / "qualification" / bam.stem
    folder.mkdir(parents=True,exist_ok=False)
    if not Path(str(bam)+".bai").exists():
        pysam.index(str(bam))
    panel=stage/"ref/HapMapChrX.gz"
    original=folder/"chrX.icnts.gz"
    command([upstream/"angsd","-i",bam,"-r",REGION,"-doCounts",1,"-iCounts",1,"-minMapQ",30,
             "-minQ",30,"-out",folder/"chrX"], folder/"count-source.log")
    java=["java","-Xmx3g","-jar",jar,"angsd"]
    command(java+["counts","--bam",bam,"--revision","0.935","--region",REGION,"--min-mapq",30,
                  "--min-baseq",30,"--out",folder/"counts"],folder/"count-java.log")
    native=folder/"counts/counts.icnts.gz"
    assert digest(native,True)==digest(original,True)
    exact=command([upstream/"misc/contamination","-a",original,"-h",panel],folder/"eager-defaults.log",False)
    fixed=command([upstream/"misc/contamination","-a",original,"-h",panel,"-p",2,"-s",7],
                  folder/"fixed.log",False)
    command(java+["estimate","--counts",native,"--hapmap",panel,"--seed",7,"--threads",2,
                  "--out",folder/"estimate"],folder/"estimate-java.log")
    with (folder/"estimate/results.tsv").open() as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    with (folder/"estimate/sites.tsv").open() as stream:
        sites=sum(1 for _ in csv.DictReader(stream,delimiter="\t"))
    log=(folder/"fixed.log").read_text()
    expected=int(re.search(r"We have nSNP sites: (\d+)",log).group(1))
    assert expected==sites and len(rows)==4
    warns=(folder/"estimate/WARNINGS.md").read_text() if (folder/"estimate/WARNINGS.md").exists() else ""
    if sites==0:
        assert fixed != 0 and exact!=0 and "nJack>0" in log
        assert all(math.isnan(float(row[key])) for row in rows for key in FIELDS)
        assert "No informative" in warns
        outcome="zero_site_warning"
        agreements=0
    else:
        from decimal import Decimal
        assert fixed==exact==0
        models={(row[0],row[1]):row[2:] for row in re.findall(PATTERN,log)}
        assert len(models)==4
        agreements=0
        for row in rows:
            for key,display in zip(FIELDS,models[(row["method"],row["likelihood"])],strict=True):
                ref=float(display);actual=float(row[key])
                if math.isfinite(ref):
                    tolerance=0.5*float(Decimal(10)**Decimal(display).as_tuple().exponent)+max(5e-13,abs(ref)*2e-12)
                    agreements+=int(math.isfinite(actual) and abs(actual-ref)<=tolerance)
                else:
                    agreements+=int((math.isnan(ref) and math.isnan(actual)) or actual==ref)
        if sites==1:
            assert "Only one informative" in warns
            assert all(math.isnan(float(row["SE_MoM"])) for row in rows)
            outcome="single_site_warning"
        else:
            outcome="multiple_site_source_comparison"
            assert agreements==16,(agreements,folder/"fixed.log",folder/"estimate/results.tsv")
    report=dict(outcome=outcome,informative_sites=sites,source_default_exit=exact,source_fixed_exit=fixed,
                matching_fitted_fields=agreements,decompressed_counts_equal=True,sha256_decoded_counts=digest(original,True))
    with (folder/"private-comparison.json").open("x") as stream:
        json.dump(report,stream,indent=2);stream.write("\n")


def publish(stage,out):
    reports=[json.loads(path.read_text()) for path in sorted((stage/"qualification").glob("*/private-comparison.json"))]
    assert reports
    types=[r["outcome"] for r in reports]
    deeper=[r for r in reports if r["outcome"]=="multiple_site_source_comparison"]
    summary=dict(status="PASS",paper="P071",complete_public_human_deposited_BAMs=len(reports),software="ANGSD 0.935 and OmicsMatic 0.4.1",
        package_sha256=JAR_SHA,count_region=REGION,min_mapping_quality=30,min_base_quality=30,all_decompressed_counts_equal=all(r["decompressed_counts_equal"] for r in reports),
        zero_informative_window_warning=types.count("zero_site_warning"),single_informative_window_warning=types.count("single_site_warning"),
        multiple_informative_window_comparisons=len(deeper),multiple_window_fitted_fields_compared=16*len(deeper),
        multiple_window_fitted_fields_agree=sum(r["matching_fitted_fields"] for r in deeper),
        count_scope="Source BAM to all retained position/base records. Source estimate with unmodified historical defaults, and numerical comparison with two workers and seed 7.",
        outcome="Zero sites abort the historical estimator and yield an explicit no-estimate warning in Java. One site supplies no reliable leave-one-out uncertainty. Results are technical controls on coded archive data; the paper did not publish its historical command or link these accessions to Table S1 rows.")
    with out.open("x") as f:
        json.dump(summary,f,indent=2);f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("stage",type=Path)
    p.add_argument("--bam",type=Path);p.add_argument("--upstream",type=Path);p.add_argument("--jar",type=Path)
    p.add_argument("--publish",type=Path);a=p.parse_args()
    if a.publish:publish(a.stage,a.publish)
    else:audit(a.bam.resolve(),a.stage.resolve(),a.upstream.resolve(),a.jar.resolve())
