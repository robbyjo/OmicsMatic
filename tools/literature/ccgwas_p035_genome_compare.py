"""Compare all native and original genome-wide CC-GWAS outputs by variant ID and published precision."""
import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from ccgwas_p035_release_inputs import digest


HEAD = "SNP CHR BP EA NEA OLS_beta OLS_se OLS_pval Exact_beta Exact_se Exact_pval CCGWAS_signif".split()
LEADS = {"rs10774603", "rs4950119"}


def sort_rows(path, target, native):
    opener = gzip.open if path.suffix == ".gz" else open
    env = dict(os.environ, LC_ALL="C")
    with opener(path, "rt") as data, target.open("xb") as dest:
        if data.readline().split()[:12] != HEAD:
            raise ValueError("Unexpected CC-GWAS table schema in " + str(path))
        sort = subprocess.Popen(["sort","-t","\t","-k1,1","-S","512M","--parallel=2","-T",str(target.parent)],
                                stdin=subprocess.PIPE, stdout=dest, env=env, encoding="utf8")
        try:
            for line in data:
                fields = line.split()
                if len(fields) != (23 if native else 12):
                    raise ValueError("Truncated variant row in " + str(path))
                sort.stdin.write("\t".join(fields[:12]) + "\n")
        finally:
            sort.stdin.close()
            if sort.wait():
                raise RuntimeError("SNP sorting failed")


def precision(text):
    mantissa, _, exponent = text.lower().partition("e")
    places = len(mantissa.partition(".")[2])
    return 0.5 * 10 ** (int(exponent or "0") - places)


def rows(stream):
    previous = None
    for line in stream:
        row = line.rstrip("\n").split("\t")
        if row[0] == previous:
            raise ValueError("Duplicate SNP in output: " + previous)
        previous = row[0]
        yield row


def compare(original, native, scratch):
    columns = HEAD[5:11]
    different = Counter({k:0 for k in columns})
    maxima = {k:0.0 for k in columns}
    matches = Counter()
    leads = {}
    with tempfile.TemporaryDirectory(dir=str(scratch)) as name, ExitStack() as opened:
        files = [Path(name)/v for v in ("original.tsv","native.tsv")]
        sort_rows(original, files[0], False)
        sort_rows(native, files[1], True)
        a, b = [rows(opened.enter_context(p.open())) for p in files]
        x, y = next(a, None), next(b, None)
        while x is not None or y is not None:
            if y is None or (x is not None and x[0] < y[0]):
                matches["original_only"] += 1
                x = next(a, None)
                continue
            if x is None or x[0] > y[0]:
                matches["native_only"] += 1
                y = next(b, None)
                continue
            matches["joined"] += 1
            matches["position_or_allele_difference"] += x[:5] != y[:5]
            a_flag, b_flag = int(x[11]), int(y[11])
            matches["significance_difference"] += a_flag != b_flag
            matches["upstream_positive"] += a_flag
            matches["native_positive"] += b_flag
            for i, field in enumerate(columns, 5):
                u, v = float(x[i]), float(y[i])
                if not (math.isfinite(u) and math.isfinite(v)):
                    raise ValueError("Nonfinite result in " + field)
                delta = abs(u-v)
                if delta > precision(x[i]) + 1e-13 * abs(v):
                    different[field] += 1
                maxima[field] = max(maxima[field], delta)
            if x[0] in LEADS:
                leads[x[0]] = {"source":dict(zip(HEAD[5:],x[5:])), "native":dict(zip(HEAD[5:],y[5:]))}
            matches["native_below_paper_threshold_and_upstream_filter"] += (b_flag and float(y[7]) < 5e-8/91 and float(y[10]) < 1e-4)
            x, y = next(a,None), next(b,None)
    return {"original_sha256":digest(original,"sha256"),"native_sha256":digest(native,"sha256"),
            "rows":matches,"numerical_fields_outside_original_rounding":different,"maximum_absolute_difference":maxima,
            "leads_already_reported_in_P035":leads}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("original","native","scratch","out"):
        p.add_argument(name,type=Path)
    args=p.parse_args()
    result=compare(args.original,args.native,args.scratch)
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
