"""Compare the public Shimao human BAM controls with the original executable and the packaged Java CLI."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import re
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
    import resource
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
    with (folder/"execution-status.json").open("x") as out:
        json.dump(dict(source_default_exit=exact,source_fixed_exit=fixed),out)
    review(folder)


def review(folder, source_folder=None, exits=None):
    """Compare output against a retained source run, or against its corresponding local run."""
    source_folder=source_folder or folder
    if exits is None:
        exits=json.loads((folder/"execution-status.json").read_bytes())
    exact=exits["source_default_exit"];fixed=exits["source_fixed_exit"]
    original=source_folder/"chrX.icnts.gz";native=folder/"counts/counts.icnts.gz"
    counts_sha=digest(original,True)
    assert digest(native,True)==counts_sha
    discordant=[]
    with (folder/"estimate/results.tsv").open() as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    with (folder/"estimate/sites.tsv").open() as stream:
        sites=sum(1 for _ in csv.DictReader(stream,delimiter="\t"))
    log=(source_folder/"fixed.log").read_text()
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
                    matches=math.isfinite(actual) and abs(actual-ref)<=tolerance
                else:
                    matches=(math.isnan(ref) and math.isnan(actual)) or actual==ref
                agreements+=int(matches)
                if not matches:
                    discordant.append(f"Method {row['method']} {row['likelihood']} {key}")
        if sites==1:
            assert agreements==12 and all(float(v[3])==0 for v in models.values())
            assert all(math.isnan(float(row["SE_ML"])) for row in rows)
            assert "Only one informative" in warns
            assert all(math.isnan(float(row["SE_MoM"])) for row in rows)
            outcome="single_site_warning"
        else:
            outcome="multiple_site_source_comparison"
            assert agreements+len(discordant)==16
    report=dict(outcome=outcome,informative_sites=sites,source_default_exit=exact,source_fixed_exit=fixed,
                matching_fitted_fields=agreements,fields_outside_source_tolerance=discordant,
                decompressed_counts_equal=True,sha256_decoded_counts=counts_sha)
    with (folder/"private-comparison.json").open("x") as stream:
        json.dump(report,stream,indent=2);stream.write("\n")
    if sites>1 and discordant:
        raise SystemExit("Numerical comparison incomplete. See private-comparison.json for fields outside the original source-display tolerance.")


def publish(stage,out):
    reports=[json.loads(path.read_text()) for path in sorted((stage/"qualification").glob("*/private-comparison.json"))]
    assert reports
    types=[r["outcome"] for r in reports]
    deeper=[r for r in reports if r["outcome"]=="multiple_site_source_comparison"]
    one=[r for r in reports if r["outcome"]=="single_site_warning"]
    assert all(r["matching_fitted_fields"]==12 for r in one)
    divergent=[name for r in deeper for name in r.get("fields_outside_source_tolerance",[])]
    compared=16*len(deeper);matched=sum(r["matching_fitted_fields"] for r in deeper)
    assert matched+len(divergent)==compared
    summary=dict(status="PARTIAL" if divergent else "PASS",paper="P071",complete_public_human_deposited_BAMs=len(reports),software="ANGSD 0.935 and OmicsMatic 0.4.1",
        package_sha256=JAR_SHA,count_region=REGION,min_mapping_quality=30,min_base_quality=30,all_decompressed_counts_equal=all(r["decompressed_counts_equal"] for r in reports),
        zero_informative_window_warning=types.count("zero_site_warning"),single_informative_window_warning=types.count("single_site_warning"),
        one_window_historical_zero_ML_SE_and_native_undefined_fields=4*len(one),
        multiple_informative_window_comparisons=len(deeper),multiple_window_fitted_fields_compared=compared,
        multiple_window_fitted_fields_agree=matched,multiple_window_fitted_fields_outside_tolerance=len(divergent),
        multiple_window_outside_tolerance_by_field={k:divergent.count(k) for k in sorted(set(divergent))},
        numerical_criterion="Each finite field must agree within half the last displayed source unit plus max(5e-13, abs(source) * 2e-12). Nonfinite outputs must agree in kind.",
        user_action="Use original ANGSD 0.935 for fields outside the source-display tolerance." if divergent else "No multi-window numerical discrepancies observed.",
        count_scope="Source BAM to all retained position/base records. Source estimate with unmodified historical defaults, and numerical comparison with two workers and seed 7.",
        outcome="Zero sites abort the historical estimator and yield an explicit no-estimate warning in Java. One site supplies no reliable leave-one-out uncertainty. Results are technical controls on coded archive data; the paper did not publish its historical command or link these accessions to Table S1 rows.")
    with out.open("x") as f:
        json.dump(summary,f,indent=2);f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("stage",type=Path)
    p.add_argument("--bam",type=Path);p.add_argument("--upstream",type=Path);p.add_argument("--jar",type=Path)
    p.add_argument("--publish",type=Path);p.add_argument("--review-existing",type=Path);a=p.parse_args()
    if a.publish:publish(a.stage,a.publish)
    elif a.review_existing:review(a.review_existing)
    else:audit(a.bam.resolve(),a.stage.resolve(),a.upstream.resolve(),a.jar.resolve())
