#!/usr/bin/env python3
"""Compare authentic direct APEX and packaged execution on two public GEUVADIS data partitions."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import subprocess
from pathlib import Path

COV = [".vcov.bin", ".vcov.idx.gz", ".vcov.idx.gz.csi"]
CIS = [".cis_gene_table.txt.gz", ".cis_gene_table.txt.gz.csi", ".cis_sumstats.txt.gz",
       ".cis_sumstats.txt.gz.csi", ".cis_long_table.txt.gz"]
MODES = {"ivw0": ("marginal", ["--weight", "ivw0"], ["--meta", "--weights", "IVW-0"]),
         "ivw1": ("marginal", ["--weight", "ivw1"], ["--meta", "--weights", "IVW-1"])}
for mode, cutoff, backward in [("forward", "1e-5", False), ("backward", "1e-5", True),
                               ("strict", "1e-100", False)]:
    MODES[mode] = ("stepwise", ["--pvalue", cutoff, "--rsq", "0.7"] + (["--backward"] if backward else []),
                   ["--stepwise", "--weights", "IVW-0", "--use-marginal-pval", "--pvalue", cutoff, "--rsq", "0.7"]
                   + (["--backward", cutoff] if backward else []))


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(args, log, expected=0):
    with log.open("wb") as f:
        res = subprocess.run([str(x) for x in args], stdout=f, stderr=subprocess.STDOUT)
    if res.returncode != expected:
        raise RuntimeError(f"{args[0]} exited {res.returncode}; see {log}")


def direct(exe, inputs, dest):
    dest.mkdir()
    for group in ["A", "B"]:
        work = dest / group
        work.mkdir()
        common = ["--vcf", inputs/group/"geno.vcf.gz", "--cov", inputs/group/"cov.tsv", "--field", "GT",
                  "--threads", "1", "--window", "1000000", "--out", work/"cohort"]
        run([exe, "store", "--make-vcov", *common], work/"store.log")
        run([exe, "cis", "--bed", inputs/group/"expression.bed.gz", "--long", *common], work/"cis.log")
    prefixes = ",".join(str(dest / group / "cohort") for group in ["A", "B"])
    for name, (_, _, flags) in MODES.items():
        work = dest / name
        work.mkdir()
        run([exe, "meta", "--sumstats", prefixes, "--out", work/"meta", "--threads", "1", "--window",
             "1000000", *flags], work/"meta.log")


def packaged(args, dest):
    dest.mkdir()
    launcher = ["java", "-jar", args.jar, "apex-qtl"]
    def call(op, flags, key, expected=0, exe=None):
        run([*launcher, op+"-original", "--apex", exe or args.apex, "--out", dest/key, *flags],
            dest/(key+".log"), expected)
    for group in ["A", "B"]:
        data = args.inputs / group
        common = ["--vcf", data/"geno.vcf.gz", "--covariates", data/"cov.tsv", "--field", "GT", "--threads", "1",
                  "--window", "1000000"]
        call("cohort", [*common, "--expression", data/"expression.bed.gz"], group)
        if group == "A":
            call("store", common, "separate-store")
            call("cis", [*common, "--expression", data/"expression.bed.gz"], "separate-cis")
    cohorts = dest/"cohorts.tsv"
    cohorts.write_text("study\tprefix\nA\tA/cohort\nB\tB/cohort\n")
    for key, (op, flags, _) in MODES.items():
        call(op, ["--cohorts", cohorts, *flags], key)
    call("marginal", ["--cohorts", cohorts], "missing-runtime", 3, dest/"absent-executable")
    missing = dest/"missing-index"
    missing.mkdir()
    for suffix in CIS + COV:
        if suffix != ".vcov.idx.gz.csi":
            (missing/("cohort"+suffix)).symlink_to(dest/"A"/("cohort"+suffix))
    incomplete = dest/"incomplete.tsv"
    incomplete.write_text("study\tprefix\nA\tmissing-index/cohort\n")
    call("marginal", ["--cohorts", incomplete], "missing-index-result", 3)
    for d, text in [("missing-runtime", "APEX_BIN"), ("missing-index-result", "indexed input"),
                    ("strict", "threshold-supported"), ("ivw1", "highest-position")]:
        assert text in (dest/d/"WARNINGS.md").read_text(), (d, text)
    for d in ["missing-runtime", "missing-index-result"]:
        assert not (dest/d/"meta.cis_meta.svar.tsv").exists()


def compare(a, b):
    ha, hb = sha(a), sha(b)
    if ha == hb:
        return {"sha256": ha, "bytes": a.stat().st_size, "comparison": "identical bytes"}
    if a.suffix == ".gz":
        x, y = gzip.decompress(a.read_bytes()), gzip.decompress(b.read_bytes())
        if x == y:
            return {"direct_sha256": ha, "packaged_sha256": hb,
                    "decoded_sha256": hashlib.sha256(x).hexdigest(), "comparison": "identical decoded bytes"}
    raise ValueError(f"Scientific outputs differ: {a} vs {b}")


def table(p):
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        reader.fieldnames = [x.lstrip("#") for x in reader.fieldnames]
        return list(reader)


def locus(row):
    return (row["gene"], "_".join(row[k] for k in ("pos", "ref", "alt")))


def observed_tie(inputs):
    variants = {(12580513, "G", "A"), (12610946, "G", "T")}
    result = {}
    for group in ["A", "B"]:
        observed = []
        with gzip.open(inputs/group/"geno.vcf.gz","rt") as vcf:
            for line in vcf:
                if line.startswith("#"):
                    continue
                fields = line.rstrip().split("\t")
                if fields[0] == "18" and (int(fields[1]), fields[3], fields[4]) in variants:
                    assert fields[8] == "GT"
                    observed.append([None if "." in gt else sum(int(a) for a in gt.replace("|","/").split("/"))
                                     for gt in fields[9:]])
        assert len(observed) == 2 and len(observed[0]) == len(observed[1])
        pairs = list(zip(*observed))
        result[group] = {"people":len(pairs), "missing_in_either":sum(None in v for v in pairs),
                         "discordant_alt_counts":sum(a != b for a,b in pairs)}
    return result


def summarize(args, raw, cli):
    products = {}
    for group in ["A", "B"]:
        for s in COV + CIS:
            key = group+"/cohort"+s
            products[key] = compare(raw/key, cli/key)
            if group == "A":
                op = "separate-store" if s in COV else "separate-cis"
                products[op+"/cohort"+s] = compare(raw/key, cli/op/("cohort"+s))
    mode_stats = {}
    marginal = None
    for name, (op, _, _) in MODES.items():
        fname = "meta.cis_meta."+("svar" if op == "marginal" else "stepwise")+".tsv"
        key = name+"/"+fname
        products[key] = compare(raw/key, cli/key)
        rows = table(raw/key)
        pv = "pval" if op == "marginal" else "pval_joint"
        estimates = {c: [float(r[c]) for r in rows] for c in ["beta", "se", pv]}
        assert all(math.isfinite(x) for col in estimates.values() for x in col)
        s = {"rows": len(rows), "ranges": {c: [min(v), max(v)] for c, v in estimates.items()}}
        if op == "marginal":
            keys = {locus(r) for r in rows}
            assert len(keys) == len(rows)
            if marginal is None:
                marginal = keys
            assert keys == marginal
        else:
            s["ordered_signals"] = [{k:r[k] for k in ("gene", "signal", "variant", "beta", "se",
                                                      "pval_joint", "pval_stepwise", "pval_marginal", "pval_signal")}
                                    for r in rows]
            assert all((r["gene"],r["variant"].split("_",1)[1]) in marginal for r in rows)
            threshold = float(MODES[name][1][1])
            s["first_leads_above_requested_entry_pvalue"] = sum(
                r["signal"].startswith("1:") and float(r["pval_stepwise"]) > threshold for r in rows)
        mode_stats[name] = s
    cohorts = {g:table(raw/g/"cohort.cis_long_table.txt.gz") for g in ["A","B"]}
    shared = {locus(r) for r in cohorts["A"]} & {locus(r) for r in cohorts["B"]}
    omitted = sorted(shared-marginal)
    terminal = {}
    for g, loc in shared:
        if g not in terminal or int(loc.split("_")[0]) > int(terminal[g].split("_")[0]):
            terminal[g] = loc
    assert len(omitted) == 8 and set(terminal.items()) == set(omitted)
    return {"runtime_release":args.release, "upstream_executable_sha256":sha(args.apex),
            "packaged_jar_sha256":sha(args.jar), "dataset":"Two disjoint GEUVADIS LCL partitions of 223 and 222 donors; GRCh38 chr18",
            "covariates":26, "window_bp":1000000, "cohort_cis_rows":{g:len(t) for g,t in cohorts.items()},
            "common_cis_rows":len(shared), "missing_shared_terminal_variants":dict(omitted),
            "SPIRE1_12580513_G_A_vs_12610946_G_T":observed_tie(args.inputs),
            "modes":mode_stats, "scientific_files":products, "scientific_comparisons_passed":len(products),
            "skipped_with_exit_3":["missing executable","missing covariance-index CSI"],
            "warnings_checked":["missing binary setup","missing prefix index","eight terminal marginal omissions",
                                "strict threshold above-entry initial signals"]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["direct","verify"])
    p.add_argument("--inputs",type=Path,required=True,help="directory containing A/ and B/ genotype/expression/covariates")
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--apex",type=Path,required=True)
    p.add_argument("--release",required=True,choices=["source-2023","binary-2021"])
    p.add_argument("--jar",type=Path)
    p.add_argument("--jar-sha256")
    p.add_argument("--receipt",type=Path)
    a=p.parse_args()
    a.inputs=a.inputs.resolve();a.apex=a.apex.resolve();a.work=a.work.resolve()
    raw=a.work/"direct";cli=a.work/"packaged"
    if a.phase=="direct":
        a.work.mkdir()
        direct(a.apex,a.inputs,raw)
    else:
        if not a.jar or not a.jar_sha256 or sha(a.jar)!=a.jar_sha256 or not a.receipt or a.receipt.exists():
            p.error("Verification requires the exact packaged JAR digest and a new receipt")
        a.jar=a.jar.resolve()
        packaged(a,cli)
        result=summarize(a,raw,cli)
        a.receipt.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        print({k:v["rows"] for k,v in result["modes"].items()}, result["scientific_comparisons_passed"])


if __name__=="__main__":
    main()
