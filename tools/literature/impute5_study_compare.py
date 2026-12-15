"""Check all fields against the released THORIN encoder and summed dosages against held-out GT."""
from contextlib import ExitStack
import gzip
from itertools import zip_longest
import json
import math
from pathlib import Path
from statistics import median
import sys


def open_vcf(stack, path):
    stream = stack.enter_context(gzip.open(path, "rt"))
    for line in stream:
        if line.startswith("#CHROM"):
            return line.rstrip().split("\t")[9:], (line.rstrip().split("\t") for line in stream)
    raise ValueError(f"Missing sample header in {path}")


def close_rows(rows):
    for group in zip_longest(*rows):
        if any(r is None for r in group):
            raise ValueError("Different number of VCF records")
        if any(r[:5] != group[0][:5] for r in group[1:]):
            raise ValueError("Different allele keys or order")
        yield group


def compare_encoder(stage, mode, role):
    with ExitStack() as stack:
        x, expected = open_vcf(stack, stage/"author"/mode/f"source.{role}_haplotype.vcf.gz")
        y, actual = open_vcf(stack, stage/"normal"/mode/f"{role}.vcf.gz")
        assert x == y and len(set(x)) == len(x)
        sites = gt = ds = gp = missing = 0
        max_ds = max_gp = 0.
        for a, b in close_rows([expected, actual]):
            assert a[:9] == b[:9] and a[8] == "GT:DS:GP" and len(a) == len(b) == len(x)+9
            sites += 1
            for aa, bb in zip(a[9:], b[9:]):
                u, v = aa.split(":"), bb.split(":")
                assert u[0] == v[0]
                gt += 1
                if u[1] == ".":
                    assert v[1] == "." and u[0] == "./."
                    missing += 1
                else:
                    max_ds = max(max_ds, abs(float(u[1]) - float(v[1])))
                    ds += 1
                ca, cb = [list(map(float, part[2].split(","))) for part in (u, v)]
                assert len(ca) == len(cb) == 3 and all(math.isfinite(q) for q in ca+cb)
                if u[1] == ".":
                    assert ca == cb == [0,0,0]
                max_gp = max(max_gp, *(abs(i-j) for i,j in zip(ca,cb)))
                gp += 3
        assert max(max_ds, max_gp) < 1e-12
        return dict(sites=sites, samples=len(x), matching_gt=gt, missing_ds=missing,
                    compared_ds=ds, compared_gp_components=gp, max_ds_error=max_ds, max_gp_error=max_gp)


def compare_truth(stage):
    with ExitStack() as stack:
        sources = [stage/"normal"/"prefiltered"/(s+".vcf.gz") for s in ("maternal","paternal")]
        sources += [stage/"imputed.vcf.gz", stage/"truth.vcf.gz"]
        opened = [open_vcf(stack,p) for p in sources]
        names = opened[0][0]
        idx = [[labels.index(n) for n in names] for labels,_ in opened]
        assert all(len(labels)==len(names)==len(set(labels)) for labels,_ in opened)
        nsites = pairs = typed = 0
        squared = []
        r2 = []
        sum_error = 0.
        for m,p,src,truth in close_rows([r for _,r in opened]):
            if "TYPED" in src[7].split(";"):
                typed += 1
                continue
            nsites += 1
            dosage, called = [], []
            fmt = src[8].split(":").index("HDS")
            for i,j,k,l in zip(*idx):
                d = float(m[i+9].split(":")[1]) + float(p[j+9].split(":")[1])
                staged = sum(map(float,src[k+9].split(":")[fmt].split(",")))
                sum_error = max(sum_error, abs(staged-d))
                t = truth[l+9].split(":")[0].replace("/","|").split("|")
                if "." not in t:
                    dosage.append(d); called.append(sum(map(int,t)))
            pairs += len(called)
            squared.append(math.fsum((a-b)**2 for a,b in zip(dosage,called)))
            if len(set(called))<2 or len(set(dosage))<2:
                continue
            a,b = sum(dosage)/len(dosage), sum(called)/len(called)
            sxx = math.fsum((v-a)**2 for v in dosage)
            syy = math.fsum((v-b)**2 for v in called)
            sxy = math.fsum((x-a)*(y-b) for x,y in zip(dosage,called))
            r2.append(sxy*sxy/(sxx*syy))
        assert sum_error<1e-12 and nsites and pairs
        return dict(withheld_sites=nsites, typed_excluded=typed, observed_pairs=pairs,
                    max_abs_difference_summed_projected_ds_vs_input_hds=sum_error,
                    pooled_rmse=math.sqrt(math.fsum(squared)/pairs), defined_site_r2=len(r2),
                    undefined_site_r2=nsites-len(r2), mean_defined_site_r2=math.fsum(r2)/len(r2),
                    median_defined_site_r2=median(r2))


def report(stage):
    modes = ("prefiltered","paper","tutorial")
    result = {m:{role:compare_encoder(stage,m,role) for role in ("maternal","paternal","differential")} for m in modes}
    statuses = {m:json.loads((stage/"normal"/m/"analysis-status.json").read_text()) for m in modes}
    assert all(s["exit_code"]==0 for s in statuses.values())
    return {"control":json.loads((stage/"prepared"/"control.json").read_text()),"encoder":result,
            "status":statuses, "heldout_truth":compare_truth(stage)}


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=2, allow_nan=False))
