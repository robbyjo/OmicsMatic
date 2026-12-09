"""Independently calculate unphased, biallelic LD with fixed single-marker frequencies.

Enumerate all diplotypes that could produce the observed hard calls. Use exact
rational Sturm counts for the interior stationary points and compare both
feasible boundaries. All dependencies are in the Python standard library.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from pathlib import Path

ZERO = (Q(0),)
ONE = (Q(1),)
HAPLOTYPES = tuple(itertools.product((0, 1), repeat=2))


def trim(coef):
    coef = list(coef)
    while len(coef) > 1 and not coef[-1]:
        coef.pop()
    return tuple(coef) if coef else ZERO


def add(a, b):
    return trim(x + y for x, y in itertools.zip_longest(a, b, fillvalue=0))


def multiply(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return trim(out)


def divide(a, b):
    if b == ZERO:
        raise ValueError("Zero polynomial divisor")
    rem = list(a)
    quotient = [Q(0)] * max(1, len(a) - len(b) + 1)
    for i in range(len(a) - len(b), -1, -1):
        q = rem[i + len(b) - 1] / b[-1]
        quotient[i] = q
        for j, c in enumerate(b):
            rem[i+j] -= c*q
    return trim(quotient), trim(rem)


def primitive(p):
    # Positive scaling preserves Sturm signs and limits coefficient growth.
    scale = math.lcm(*(c.denominator for c in p))
    nums = [int(c*scale) for c in p]
    gcd = math.gcd(*nums)
    return tuple(Q(n//gcd) for n in nums) if gcd else ZERO


def derivative(poly):
    return trim(j*c for j,c in enumerate(poly) if j)


def value(poly, x):
    result = 0
    for c in reversed(poly):
        result = result*x + c
    return result


def roots_between(poly, lo, hi):
    if poly == ZERO:
        return []
    for x in (lo, hi):
        while len(poly)>1 and not value(poly, x):
            poly, rem = divide(poly, (-x, Q(1)))
            assert rem == ZERO
    if len(poly) == 1:
        return []
    seq = [primitive(poly), primitive(derivative(poly))]
    while True:
        rem = divide(seq[-2], seq[-1])[1]
        if rem == ZERO:
            break
        seq.append(primitive(tuple(-c for c in rem)))
    def changes(x):
        signs = [value(p,x) for p in seq]
        signs = [s>0 for s in signs if s]
        return sum(a!=b for a,b in zip(signs, signs[1:]))
    def split(left, right, a, b):
        if a == b:
            return []
        mid = (left+right)/2
        if a-b == 1 and (right-left < Q(1,10**23) or value(poly,mid)==0):
            return [mid]
        # A non-root interior split gives well-defined endpoint signs on both halves.
        k = 1
        while not value(poly,mid):
            mid = left + (right-left)*Q(k,2*k+1)
            k += 1
        c = changes(mid)
        return split(left,mid,a,c) + split(mid,right,c,b)
    return split(lo,hi,changes(lo),changes(hi))


def profile(counts, p, q):
    if not counts or not (0 < p < 1 and 0 < q < 1):
        raise ValueError("At least one paired observation and two polymorphic loci are required")
    lo, hi = max(Q(0),p+q-1), min(p,q)
    # Joint frequencies for 00, 01, 10, 11 as functions of x = Pr(11).
    hap = [(1-p-q,Q(1)), (q,Q(-1)), (p,Q(-1)), (Q(0),Q(1))]
    factors = Counter()
    for g, n in counts.items():
        options = [(i,j) for i,a in enumerate(HAPLOTYPES) for j,b in enumerate(HAPLOTYPES[:i+1])
                   if (a[0]+b[0],a[1]+b[1]) == g]
        if len(options)==1:
            i,j = options[0]
            factors[hap[i]] += n
            factors[hap[j]] += n
        else:
            # Except for double heterozygotes, the unordered diplotype is unique.
            assert g == (1,1) and len(options)==2
            ambiguous = ZERO
            for i,j in options:
                ambiguous = add(ambiguous,multiply(hap[i],hap[j]))
            factors[ambiguous] += n
    numerator = ZERO
    for i,(poly,n) in enumerate(factors.items()):
        part = multiply((Q(n),), derivative(poly))
        for j,other in enumerate(factors):
            if i!=j:
                part = multiply(part,other)
        numerator = add(numerator,part)
    points = [lo, *roots_between(primitive(numerator),lo,hi), hi]
    def loglik(x):
        logs = []
        for poly,n in factors.items():
            z = value(poly,x)
            if z <= 0:
                return Decimal("-Infinity")
            logs.append(n*(Decimal(z.numerator)/Decimal(z.denominator)).ln())
        return sum(logs)
    scores = [loglik(x) for x in points]
    best = max(scores)
    if not best.is_finite():
        raise ValueError("Every feasible likelihood candidate is zero")
    maxima = [x for x,score in zip(points,scores) if best-score < Decimal("1e-35")]
    return maxima, best, loglik, len(points)-2


def stats(x, p, q):
    d = x-p*q
    variance = p*(1-p)*q*(1-q)
    limit = min(p*(1-q),q*(1-p)) if d>=0 else min(p*q,(1-p)*(1-q))
    return d*d/variance, abs(d)/limit


def selftest():
    lo,hi = Q(0),Q(1)
    poly = ONE
    for x in [lo,Q(1,5),Q(1,5),Q(1,2),Q(11,20),hi]:
        poly = multiply(poly,(-x,Q(1)))
    got=roots_between(poly,lo,hi)
    assert len(got)==3 and all(abs(a-b)<Q(1,10**21) for a,b in zip(got,[Q(1,5),Q(1,2),Q(11,20)]))
    half=Q(1,2)
    for counts,want in [(Counter({(0,0):1,(1,1):2,(2,2):1}),[half]),
                        (Counter({(2,0):1,(1,1):2,(0,2):1}),[Q(0)]),
                        (Counter({(1,1):20}),[Q(0),half])]:
        maxima,*_=profile(counts,half,half)
        assert maxima==want
    counts=Counter((a[0]+b[0],a[1]+b[1]) for a in HAPLOTYPES for b in HAPLOTYPES)
    maxima,*_=profile(counts,half,half)
    assert maxima==[Q(1,4)] and stats(maxima[0],half,half)==(0,0)
    print("Verified tied maxima, both boundary directions, linkage equilibrium, repeated roots and endpoint exclusion.")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def write_json(path, data):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data,stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write("\n")


def build_reference(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        header = next(rows)
        if len(header)<3 or len(set(header))!=len(header):
            raise ValueError("Expected a sample identifier followed by distinct markers")
        columns = [[] for _ in header[1:]]
        seen = set()
        for row in rows:
            if len(row)!=len(header) or not row[0] or row[0] in seen:
                raise ValueError("Inconsistent genotype row or duplicate sample")
            seen.add(row[0])
            for col, raw in zip(columns,row[1:]):
                if raw in ("0","1","2"):
                    col.append(int(raw))
                elif raw in ("NA",".",""):
                    col.append(None)
                else:
                    raise ValueError("Expected diploid hard calls 0, 1, 2 or a missing value")
    loci,omitted = [],[]
    for name,col in zip(header[1:],columns):
        calls = [x for x in col if x is not None]
        freq = Q(sum(calls),2*len(calls)) if calls else None
        if freq is not None and 0 < freq < 1:
            loci.append((name,col,freq))
        else:
            omitted.append(name)
    records = []
    for (name_a,col_a,p),(name_b,col_b,q) in itertools.combinations(loci,2):
        counts=Counter((a,b) for a,b in zip(col_a,col_b) if a is not None and b is not None)
        entry=dict(markers=[name_a,name_b], complete=sum(counts.values()), frequencies=[str(p),str(q)])
        if counts:
            maxima,best,_,critical=profile(counts,p,q)
            entry.update(joint_frequencies=[str(x) for x in maxima], stationary_points=critical,
                         boundary=any(x==max(0,p+q-1) or x==min(p,q) for x in maxima),
                         log_likelihood_up_to_additive_constant=str(best))
        records.append(entry)
    return dict(input_sha256=sha(path), samples=len(seen), input_markers=len(columns),
                biallelic_markers=len(loci), omitted=omitted, pairs=records)


def measured(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        data={}
        for row in csv.DictReader(f,delimiter="\t"):
            pair=tuple(sorted([row["marker_i"],row["marker_j"]]))
            if pair in data or pair[0]==pair[1]:
                raise ValueError("Duplicate or diagonal marker pair")
            v=row["ld"]
            data[pair]=(None if v in ("NA",".","NaN","") else float(v),int(row["n_complete"]))
    return data


def compare(ref, r2_path, dprime_path):
    r2s,dps = measured(r2_path), measured(dprime_path)
    expected = {tuple(sorted(r["markers"])) for r in ref["pairs"]}
    if expected!=set(r2s) or expected!=set(dps):
        raise ValueError("The input and output pair populations differ")
    results=[]
    for r in ref["pairs"]:
        key=tuple(sorted(r["markers"]))
        rs,cr=r2s[key]
        dp,cd=dps[key]
        if cr!=cd or cr!=r["complete"]:
            raise ValueError("A pair's complete-case denominator differs")
        if not cr:
            results.append(dict(markers=key,complete=0,r2=rs,dprime=dp))
            continue
        if rs is None or dp is None or not (0<=rs<=1+1e-12 and 0<=dp<=1+1e-12):
            raise ValueError("Unexpected nonfinite or out-of-range LD for an observable polymorphic pair")
        p,q=map(Q,r["frequencies"])
        maxima=list(map(Q,r["joint_frequencies"]))
        delta=math.sqrt(float(p*(1-p)*q*(1-q))*rs)
        lo,hi=max(0,p+q-1),min(p,q)
        # Absolute r and |D'| lose phase. Consider every feasible sign consistent with both.
        candidates=[]
        for sign in (1,-1):
            x=p*q+sign*Q(delta)
            if float(lo-x)>2e-12 or float(x-hi)>2e-12:
                continue
            x=max(lo,min(x,hi))
            if abs(float(stats(x,p,q)[1])-dp)<=2e-9:
                candidates.append(x)
        if not candidates:
            raise ValueError("r-squared and absolute D-prime do not describe a common haplotype frequency")
        xerr=min(float(abs(x-y)) for x in candidates for y in maxima)
        results.append(dict(markers=key,complete=cr,stationary_points=r["stationary_points"],
                            boundary=r["boundary"],tied_maxima=len(maxima)>1,nearest_joint_frequency_error=xerr,
                            nearest_r2_error=min(abs(rs-float(stats(x,p,q)[0])) for x in maxima),
                            nearest_abs_dprime_error=min(abs(dp-float(stats(x,p,q)[1])) for x in maxima)))
    finite=[r for r in results if r["complete"]]
    if not finite:
        raise ValueError("No observable marker pairs")
    tol=2**-13  # R optimize() default is double epsilon to the one-quarter power.
    summary=dict(samples=ref["samples"],input_markers=ref["input_markers"],biallelic_markers=ref["biallelic_markers"],
                 pairs=len(results),observable=len(finite),boundary_maxima=sum(r["boundary"] for r in finite),
                 tied_maxima=sum(r["tied_maxima"] for r in finite),all_complete_case_denominators_match=True,
                 max_joint_frequency_error=max(r["nearest_joint_frequency_error"] for r in finite),
                 max_r2_error=max(r["nearest_r2_error"] for r in finite),
                 max_abs_dprime_error=max(r["nearest_abs_dprime_error"] for r in finite),
                 joint_frequency_diagnostic_threshold=tol,
                 within_joint_frequency_threshold=sum(r["nearest_joint_frequency_error"]<=tol for r in finite))
    return summary,results


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    cmd=parser.add_subparsers(dest="cmd",required=True)
    cmd.add_parser("selftest")
    ref=cmd.add_parser("reference")
    ref.add_argument("--genotypes",type=Path,required=True)
    ref.add_argument("--out",type=Path,required=True)
    check=cmd.add_parser("compare")
    for flag in ("reference","r2","dprime","out","details"):
        check.add_argument("--"+flag,type=Path,required=True)
    args=parser.parse_args()
    with localcontext() as context:
        context.prec=65
        if args.cmd=="selftest":
            selftest()
        elif args.cmd=="reference":
            data=build_reference(args.genotypes)
            write_json(args.out,data)
            print("Profiled",len(data["pairs"]),"marker pairs.")
        else:
            doc,details=compare(json.loads(args.reference.read_bytes()),args.r2,args.dprime)
            doc.update(reference_sha256=sha(args.reference),r2_pairs_sha256=sha(args.r2),
                       dprime_pairs_sha256=sha(args.dprime),verifier_sha256=sha(Path(__file__)))
            write_json(args.details,details)
            write_json(args.out,doc)
            print("Compared",doc["observable"],"observable marker pairs.")
