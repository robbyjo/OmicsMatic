"""Run a synthetic six-trait batch and compare with the unmodified CBIIT/ldsc Python source."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
from types import SimpleNamespace

REV = "6c673952cee74bd5c57aef1555a03b1c015399a0"
HASHES = {
    "__init__.py": "2e94cea154085cf70658e7fbe7257687bcf27da783a57dfd886f532eb23c21b6",
    "sumstats.py": "56d1fc8b76b26ff0f93257610c5c2f20298f261747ae6d1ca07e139b0fd4936e",
    "regressions.py": "676625e556d94dae08c8b31c9426e84ee74acd6d8689f87f76d898a551ed010e",
    "irwls.py": "e0a8e7712b4cd3958c96cb37b464675dc591926aeadbc8ac1c62dd6aef153867",
    "jackknife.py": "e41eaa7126f422ab7dccb6669efa112e658a1ea6f9d5b4522bf9daafe990bc0c",
    "parse.py": "6135c9a287994669e472c49d109a2f8b302eab918f49c957ace2e9b53ca5f3bc",
    "ldscore.py": "df98f324ca775ece05a6e8f93e0584c88bde9535c360fda6ff96bb7f475e726b",
    "ldsc_utils.py": "c45145b031478e5cd374cde281803117f72044a74d61a0a75d01b37da9f27e59",
}
TRAITS = "ABCDEF"
ROWS = 6000
M = 100000
BLOCKS = 30
PLAN = [
    ("B", "A", None, None, 0, None),
    ("A", "C", 1, 1, 0, None),
    ("D", "A", None, None, None, None),
    ("D", "E", 1.02, None, 0.03, None),
    ("F", "B", None, None, None, 18),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, header, rows):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", newline="", encoding="utf8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def prepare(folder, include_invalid):
    rng = random.Random(74829)
    ref = []
    traits = {t: [] for t in TRAITS}
    for i in range(ROWS):
        snp = f"rs{i+1000}"
        ld = rng.uniform(1, 40)
        ref.append([1 + i//1000, snp, (i % 1000 + 1)*10, ld, rng.uniform(1, 16)])
        shared = rng.gauss(0, 1)
        for j, name in enumerate(TRAITS):
            if (i+7*j) % (41+j) == 0:
                continue
            n = rng.randint(62000, 91000)
            z = (.55*shared + math.sqrt(1-.55**2)*rng.gauss(0, 1))*math.sqrt(1+.28*ld*n/M)
            code = rng.randrange(4)
            a1, a2 = ("AC", "CA", "TG", "GT")[code]
            if code in (1, 3):
                z = -z
            if include_invalid and i % (53+j) == 0:
                a1, a2 = "AT"
            elif include_invalid and i % (71+j) == 0:
                a1, a2 = "AG"
            elif include_invalid and i % (101+j) == 0:
                a1, a2 = "A", "AC"
            traits[name].append((snp, a1, a2, z, n))
    write(folder / "reference.tsv.gz", "CHR SNP BP L2 W_L2", ref)
    for label, column in [("ref", 3), ("weights", 4)]:
        write(folder / (label + ".l2.ldscore.gz"), "CHR SNP BP L2",
              [r[:3]+[r[column]] for r in ref])
    for name, data in traits.items():
        rng.shuffle(data)
        data.append(("unmatched", "A", "C", 1, 69000))
        write(folder / (name + ".gz"), "SNP A1 A2 Z N", data)
    write(folder / "traits.tsv", "trait file", [(t, t + ".gz") for t in TRAITS])
    write(folder / "plan.tsv", "trait1 trait2 h2_intercept1 h2_intercept2 gcov_intercept two_step",
          [[a, b, *["free" if x is None else x for x in (i,j,k)], step or "off"]
           for a,b,i,j,k,step in PLAN])


class Log:
    def log(self, *args):
        pass


def upstream(ss, folder, plan, cutoff):
    a,b,h1,h2,cov,step = plan
    opts = SimpleNamespace(ref_ld=str(folder/"ref"), w_ld=str(folder/"weights"),
                           ref_ld_chr=None, w_ld_chr=None, M=str(M), no_check_alleles=False,
                           n_blocks=BLOCKS, chisq_max=cutoff, two_step=step,
                           intercept_h2=[h1,h2], intercept_gencov=[None,cov])
    m,weights,cols,data,_ = ss._read_ld_sumstats(opts, Log(), str(folder/(a+".gz")), alleles=True)
    other = folder/(b+".gz")
    excluded = 0
    upstream_error = None
    if cutoff is not None:
        # Exercise the unmodified reader on deliberately incompatible rows first.
        # This revision calls _align_alleles with a vector built before filtering.
        try:
            ss._read_other_sumstats(opts, Log(), str(other), data.copy(), cols)
        except KeyError as error:
            assert "Incompatible alleles" in str(error)
            upstream_error = str(error)
        assert upstream_error is not None
        right = ss._read_sumstats(opts, Log(), str(other), alleles=True)
        merged = ss._merge_sumstats_sumstats(opts, data.copy(), right.copy(), Log())
        valid = ss._filter_alleles(merged.A1 + merged.A2 + merged.A1x + merged.A2x)
        bad = set(merged.SNP[~valid])
        excluded = len(bad)
        assert excluded > 0
        # Pre-filter only the Python reference input. Java must independently find the same rows.
        other = folder/"eligible.gz"
        write(other,"SNP A1 A2 Z N", [r for r in right[["SNP","A1","A2","Z","N"]].itertuples(
            index=False,name=None) if r[0] not in bad])
    pair = ss._read_other_sumstats(opts, Log(), str(other), data, cols)
    fit = ss._rg(pair,opts,Log(),m,cols,weights,0)
    if cutoff is not None:
        pair = pair[pair.Z1**2 * pair.Z2**2 < cutoff**2]
    return fit,pair,excluded,upstream_error


def command_line(args, folder, estimates, models, two_step):
    """Check the released multi-trait CLI's rounded summary for all 15 pairs."""
    script = args.source / "ldsc.py"
    assert sha(script) == "4236e817b1c7443131a9f078390072c38bee85112e891c29351e3e7d663b8a25"
    summary = {(r["trait1"],r["trait2"]):r for r in estimates}
    diag = {(r["trait1"],r["trait2"]):r for r in models}
    seen = set()
    for i in range(len(TRAITS)-1):
        cmd = [sys.executable,"-B",script,"--rg",",".join(t+".gz" for t in TRAITS[i:]),
               "--ref-ld","ref","--w-ld","weights","--M",str(M),"--n-blocks",str(BLOCKS),
               "--out","original"+str(i)]
        if two_step:
            cmd += ["--two-step", "30"]
        proc = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, timeout=120)
        if proc.returncode:
            raise RuntimeError(proc.stderr[-1200:])
        tail = proc.stdout.split("Summary of Genetic Correlation Results")[-1]
        for line in tail.splitlines():
            fields = line.split()
            if len(fields) != 12 or fields[0] != TRAITS[i]+".gz":
                continue
            key = (TRAITS[i],fields[1].removesuffix(".gz"))
            assert key not in seen
            seen.add(key)
            for name,val in zip(("rg","se","z","p","h2_2","h2_2_se","intercept2",
                                 "intercept2_se","gcov_intercept","gcov_intercept_se"),fields[2:],strict=True):
                actual = summary[key].get(name,diag[key].get(name))
                assert abs(float(val)-float(actual)) <= 0.000050001, (key,name,val,actual)
    assert seen == set(summary)
    return len(seen)


def compare(args, ss, folder, name, plan, cutoff):
    command = [args.java, "-jar", args.jar, "ldsc-tools", "rg-batch",
               "--traits", "traits.tsv", "--reference", "reference.tsv.gz",
               "--m", str(M), "--n-blocks", str(BLOCKS), "--pairs",
               "all" if name != "selected" else "plan.tsv", "--audit-variants", "yes", "--out", name]
    if name == "all":
        command += ["--model", "two-step"]
    # The free-intercept comparison intentionally uses both executables' defaults.
    if cutoff is not None:
        command += ["--chisq-max",str(cutoff)]
    proc = subprocess.run(command, cwd=folder, timeout=180, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr[-1800:])
    result = folder/name
    pairs = read(result/"pairs.tsv")
    estimates = read(result/"correlations.tsv")
    models = read(result/"diagnostics.tsv")
    deletes = read(result/"deletes.tsv")
    assert len(pairs) == len(estimates) == len(models) == len(plan)
    assert len(deletes) == len(plan)*BLOCKS
    cli_pairs = command_line(args,folder,estimates,models,name=="all") if name != "selected" else 0
    maximum = 0
    n_values = 0
    counts = []
    excluded_counts = []
    upstream_errors = []
    for index, model in enumerate(plan):
        original, rows, excluded, upstream_error = upstream(ss,folder,model,cutoff)
        status, obs, diag = pairs[index], estimates[index], models[index]
        for record in (status,obs,diag):
            assert int(record["pair"]) == index+1
            assert (record["trait1"],record["trait2"]) == model[:2]
        assert status["status"] == diag["status"] == "OK"
        assert int(status["n_snps"]) == int(obs["n_snps"]) == len(rows)
        assert int(status["outside_left"]) == int(status["outside_right"]) == 1
        counts.append(len(rows))
        excluded_counts.append(excluded)
        if upstream_error:
            upstream_errors.append(upstream_error)
        assert sum(int(status[k]) for k in ("invalid","ambiguous","mismatch")) == excluded
        audit = read(result/f"variants-{index+1}.tsv.gz")
        assert len(audit) == ROWS
        kept = [v for v in audit if v["z2_sign"] not in ("0",".")]
        assert [v["snp"] for v in kept] == rows.SNP.tolist()
        for record, left, right in zip(kept, rows.Z1, rows.Z2, strict=True):
            assert abs(float(record["z1"])-left) < 1e-12 and abs(float(record["z2"])-right) < 1e-12
        x,y,g = original.hsq1,original.hsq2,original.gencov
        expected = dict(rg=original.rg_ratio,se=original.rg_se,z=original.z,p=original.p,
                        bias_corrected_rg=original.rg_jknife,h2_1=x.tot,h2_2=y.tot,gcov=g.tot,
                        h2_1_se=x.tot_se,h2_2_se=y.tot_se,gcov_se=g.tot_se,intercept1=x.intercept,
                        intercept2=y.intercept,gcov_intercept=g.intercept,intercept1_se=x.intercept_se,
                        intercept2_se=y.intercept_se,gcov_intercept_se=g.intercept_se)
        def check(value, reference, label):
            nonlocal maximum,n_values
            if str(reference) == "NA":
                assert value == "NA"
                return
            actual = float(value)
            expected = float(reference)
            assert math.isclose(actual,expected,rel_tol=1e-8,abs_tol=1e-9), (model,label,actual,expected)
            maximum = max(maximum,abs(expected-actual))
            n_values += 1
        for field,value in expected.items():
            check((obs if field in obs else diag)[field],value,field)
        for block in range(BLOCKS):
            d = deletes[index*BLOCKS+block]
            assert int(d["block"]) == block+1 and int(d["pair"]) == index+1
            vals = [float(obj.tot_delete_values[block,0]) for obj in (x,y,g)]
            for field,value in zip(("h2_1_delete","h2_2_delete","gcov_delete","rg_delete"),
                                   [*vals,vals[2]/math.sqrt(vals[0]*vals[1])],strict=True):
                check(d[field],value,field)
    assert len(set(counts))>1
    return dict(pairs=len(plan),original_cli_pairs=cli_pairs,first_rg=float(estimates[0]["rg"]),intersection_sizes=counts,total_rows=sum(counts),checked_numbers=n_values,
                incompatible_exclusions=excluded_counts, original_input_errors=upstream_errors,
                delete_blocks=len(deletes),maximum_absolute_error=maximum)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","source","out"):
        parser.add_argument("--"+key, required=True, type=lambda v: Path(v).resolve())
    args = parser.parse_args()
    for name, expected in HASHES.items():
        assert sha(args.source/"ldscore"/name) == expected, name
    sys.path.insert(0,str(args.source))
    from ldscore import sumstats as ss
    import numpy, scipy, pandas, bitarray
    assert Path(ss.__file__).resolve()==args.source/"ldscore"/"sumstats.py"
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        prepare(folder, False)
        all_pairs = [(a,b,None,None,None,30) for a,b in itertools.combinations(TRAITS,2)]
        reports = {"all":compare(args,ss,folder,"all",all_pairs,None)}
        free = [(a,b,None,None,None,None) for a,b in itertools.combinations(TRAITS,2)]
        reports["free"] = compare(args,ss,folder,"free",free,None)
        prepare(folder, True)
        reports["selected"] = compare(args,ss,folder,"selected",PLAN,23)
    with args.out.open("x") as f:
        json.dump(dict(jar_sha256=sha(args.jar),source_revision=REV,
                       versions=dict(python=sys.version.split()[0], numpy=numpy.__version__, scipy=scipy.__version__,
                                     pandas=pandas.__version__, bitarray=bitarray.__version__),reports=reports),f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
