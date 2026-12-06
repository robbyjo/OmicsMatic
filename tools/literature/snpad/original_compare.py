"""Compare each authentic study-independent snpAD stage and a published Vindija call interval."""
import argparse
import hashlib
import json
import math
import statistics
import subprocess
from pathlib import Path

from original_vindija import REGION


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def command(args, directory, product=None, expected=0):
    directory.mkdir(parents=True, exist_ok=True)
    with (product or directory / "stdout.log").open("wb") as out, (directory / "stderr.log").open("wb") as err:
        code = subprocess.run(list(map(str, args)), stdout=out, stderr=err).returncode
    if code != expected:
        raise ValueError(f"{directory.name} exited {code}; expected {expected}. See stderr.log.")
    return code


def calls(path):
    for line in path.open():
        if line.startswith("#"):
            continue
        chrom, pos, unused, ref, alt, qual, filt, info, fmt, values = line.rstrip().split("\t")
        fields = dict(zip(fmt.split(":"), values.split(":")))
        alleles = [ref] + alt.split(",")
        gt = tuple(sorted(alleles[int(idx)] for idx in fields["GT"].split("/")))
        pp = tuple(int(p) for p in fields["PP"].split(","))
        if len(pp) != 10:
            raise ValueError("A ten-genotype PP vector is required for this comparison")
        yield (chrom, int(pos)), (ref, gt, int(fields["DP"]), float(fields["GQ"]), pp)


def agreement(original, published):
    fitted = dict(calls(original))
    retained = shared = same = depth_same = ref_same = hetero_ref = hetero_fit = both_hetero_same = 0
    hq = hq_same = 0
    equal_gq = equal_pp = equal_pp_cells = max_pp_delta = 0
    gq_deltas = []
    depth_deltas = []
    for key, (ref, gt, dp, gq, pp) in calls(published):
        retained += 1
        if key not in fitted:
            continue
        shared += 1
        r, g, d, q, p = fitted[key]
        ref_same += r == ref
        same += gt == g
        depth_same += dp == d
        depth_deltas.append(d - dp)
        equal_gq += q == gq
        gq_deltas.append(abs(q - gq))
        equal_pp += p == pp
        equal_pp_cells += sum(a == b for a,b in zip(p, pp))
        max_pp_delta = max(max_pp_delta, max(abs(a-b) for a,b in zip(p, pp)))
        hetero_ref += gt[0] != gt[1]
        hetero_fit += g[0] != g[1]
        both_hetero_same += gt[0] != gt[1] and gt == g
        if min(q, gq) >= 30:
            hq += 1
            hq_same += gt == g
    if not shared or ref_same != shared:
        raise ValueError("Published positions or reference alleles did not align")
    return {"reconstructed": len(fitted), "deposited": retained, "shared_positions": shared,
            "reference_alleles_equal": ref_same, "genotypes_equal": same, "genotypes_different": shared - same,
            "genotype_fraction_equal": same / shared, "shared_both_gq30": hq, "gq30_genotypes_equal": hq_same,
            "shared_heterozygous_published": hetero_ref, "shared_heterozygous_reconstructed": hetero_fit,
            "shared_same_heterozygous_genotype": both_hetero_same, "equal_depth": depth_same,
            "equal_genotype_quality": equal_gq, "gq_median_absolute_difference": statistics.median(gq_deltas),
            "gq_max_absolute_difference": max(gq_deltas), "equal_complete_posterior_vectors": equal_pp,
            "same_posterior_cells": equal_pp_cells, "posterior_cells_compared": shared * 10,
            "max_absolute_phred_posterior_difference": max_pp_delta,
            "median_reconstructed_minus_published_depth": statistics.median(depth_deltas),
            "scope": "Same-position unordered allele pairs. Deposited MQ25/mappability-100 calls; reconstruction fits its own 100-kb region, combines read groups and admits all regional callable sites. Concordance with historical calls is not an accuracy estimate."}


def num_table(path):
    out = {}
    for line in path.open():
        pos, ref, obs, p = line.split()
        key = (int(pos), ref, obs)
        if key in out:
            raise ValueError("Duplicate error-model key")
        out[key] = float(p)
    return out


def numerical_fit(direct, package):
    a = [float(x) for x in (direct / "priors.txt").read_text().rstrip().split(",")]
    b = [float(x) for x in (package / "priors.txt").read_text().rstrip().split(",")]
    if len(a) != 10 or len(b) != 10:
        raise ValueError("Expected all ten priors")
    result = {"priors_compared": len(a), "prior_max_absolute_difference": max(abs(x-y) for x,y in zip(a,b)),
              "prior_bytes_equal": sha(direct / "priors.txt") == sha(package / "priors.txt")}
    if (direct / "errors.txt").exists():
        left, right = num_table(direct / "errors.txt"), num_table(package / "errors.txt")
        if not left or left.keys() != right.keys():
            raise ValueError("Missing fitted error cells")
        result.update(error_cells_compared=len(left), error_max_absolute_difference=max(abs(left[k]-right[k]) for k in left),
                      error_bytes_equal=sha(direct / "errors.txt") == sha(package / "errors.txt"))
    if (direct / "ref-bias.txt").exists():
        result["reference_bias_absolute_difference"] = abs(float((direct / "ref-bias.txt").read_text())-float((package / "ref-bias.txt").read_text()))
    if any(not math.isfinite(v) or v > 1e-9 for k,v in result.items() if "difference" in k):
        raise ValueError(f"Fitted parameter mismatch: {result}")
    return result


def compare(jar, runtime, inputs, work, receipt):
    work.mkdir(parents=True, exist_ok=False)
    bins = runtime / "bin"
    source = runtime / "source"
    def execute_pair(name, op, raw, options, files, stream=None):
        direct = work / name / "direct"
        package = work / name / "package"
        direct.mkdir(parents=True)
        raw = [str(x).replace("@DIR@", str(direct)) for x in raw]
        command(raw, direct, direct / stream if stream else None)
        args = ["java", "-jar", jar, "snpad", op, "--source", source, "--runtime-dir", runtime, "--out", package]
        for key, val in options.items():
            args += ["--" + key, val]
        command(args, work / name / "invocation")
        status = json.loads((package / "analysis-status.json").read_text())
        if status["exit_code"] != 0:
            raise ValueError("No successful package result")
        comparisons = {f: {"bytes": (direct / f).stat().st_size,
                           "equal": sha(direct / f) == sha(package / f)} for f in files}
        if not all(x["equal"] for x in comparisons.values()):
            raise ValueError(f"File content disagreement at {name}")
        counts = json.loads((package / "original-result.json").read_text())["metrics"]
        cases[name] = {"direct_exit": 0, "packaged_exit": 0, "files": comparisons, "metrics": counts,
                       "status": status["status"], "warnings": (package / "WARNINGS.md").exists()}
        if op == "fit-original":
            cases[name].update(numerical_fit(direct, package))
        return direct, package
    cases = {}
    bam, fai, ref = inputs / "region.bam", inputs / "region.bam.bai", inputs / "chr21.fa"
    prep = ["-i", fai, "-f", ref]
    io = {"bam": bam, "index": fai, "reference": ref}
    d,p = execute_pair("full_prepare", "prepare-original",
               [bins / "Bam2snpAD", *prep, "-r", REGION, "-Q", 25, "-q", 30, "-s", 15, bam],
               {**io,"region": REGION, "mapping-quality": "25","base-quality":"30","profile-end-length":"15"},
               ["sites.snpAD"], "sites.snpAD")
    sites = d / "sites.snpAD"
    params = ["-c", 4, "-o", "@DIR@/priors.txt"]
    fit, fit_pack = execute_pair("joint_fit", "fit-original", [bins / "snpAD", *params, "-O", "@DIR@/errors.txt", sites],
                      {"cpus":"4", "input":sites}, [], "fit.log")
    pfile, efile = fit / "priors.txt", fit / "errors.txt"
    floor = "0.0000000003333333333333"
    args = ["-e", efile, "-p", pfile, "-N", "Vindija33.19", "-Z", floor]
    c, pc = execute_pair("full_calls", "call-original", [bins / "snpADCall", *args, sites],
                    {"input":sites,"priors":pfile,"errors":efile,"name":"Vindija33.19","set-zero-priors":floor},
                    ["calls.vcf"], "calls.vcf")
    deposited = agreement(c / "calls.vcf", inputs / "published.vcf")
    groups = subprocess.check_output(["samtools","view","-H",bam], text=True)
    ids = [s[3:] for line in groups.splitlines() if line.startswith("@RG\t")
           for s in line.split("\t") if s.startswith("ID:")]
    if len(ids) < 2:
        raise ValueError("Two independent read-group partitions are required")
    bed = work / "intervals.bed"
    bed.write_text("21\t20000000\t20008000\n")
    subsets = []
    for i, partition in enumerate((ids[::2],ids[1::2])):
        grouping = ",".join(partition)
        d,_ = execute_pair("partition" + str(i), "prepare-original", [bins/"Bam2snpAD", *prep, "-F",bed,"-b","-A",
               "--merge_ends","-s",3,"-o",i*4,"-R",grouping,bam],
               {**io,"regions":bed,"bed":"true","array":"true","merge-ends":"true","profile-end-length":"3","offset":str(i*4),"read-groups":grouping},
               ["sites.snpAD"],"sites.snpAD")
        subsets.append(d/"sites.snpAD")
    entries = work / "input.tsv"
    entries.write_text("input\n"+"".join(str(p.relative_to(work))+"\n" for p in subsets))
    jd,_ = execute_pair("join_libraries","join-original",[bins/"snpADjoin",*subsets],{"inputs":entries},
                       ["sites.snpAD"],"sites.snpAD")
    joined = jd/"sites.snpAD"
    execute_pair("fast_joint","fit-original",[bins/"snpAD",*params,"-O","@DIR@/errors.txt","-F","--max_gt_freq",
                 "0.1","-p","0.0002",joined],{"cpus":"4","input":joined,"fast":"true","max-genotype-frequency":"0.1","prior-error":"0.0002"},[],"fit.log")
    execute_pair("bias_joint","fit-original",[bins/"snpAD",*params,"-O","@DIR@/errors.txt","-B","--refbias_out",
                 "@DIR@/ref-bias.txt",joined],{"cpus":"4","input":joined,"estimate-ref-bias":"true"},[],"fit.log")
    sd,sp = execute_pair("single_pass","fit-original",[bins/"snpAD",*params,"-R","-e",efile,sites],
                 {"cpus":"4","input":sites,"no-repeat":"true","initial-errors":efile},[],"fit.log")
    if (sp/"errors.txt").exists() or not (sp/"WARNINGS.md").exists():
        raise ValueError("Single-pass output must retain its no-error-update warning")
    for mode, key in (("--gl","gl"),("--pplog","pplog")):
        execute_pair(key,"call-original",[bins/"snpADCall",*args,mode,"-B","0.13",sites],
                     {"input":sites,"priors":pfile,"errors":efile,"name":"Vindija33.19","set-zero-priors":floor,
                      "ref-bias":"0.13",key:"true"},["calls.vcf"],"calls.vcf")
    output = {"status":"PASS","jar_sha256":sha(jar),"release":"0.3.11","cases":cases,
              "acquisition":json.loads((inputs/"acquisition.json").read_text()),
              "historical_vcf":deposited}
    with receipt.open("x") as out:
        json.dump(output,out,indent=2)
        out.write("\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("jar","runtime","inputs","work","receipt"):
        cli.add_argument("--"+key,type=lambda s:Path(s).resolve(),required=True)
    compare(**vars(cli.parse_args()))
