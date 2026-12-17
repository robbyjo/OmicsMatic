# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Sun et al. S1 frequencies and public S5 numeric summaries. No upstream program needed."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import random
import re
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

import pdfplumber

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
PINS = {
    "PMC12597819.1.xml":"c29583a678f574231e1e73076ee794f91ad798934d14b12cf6146f2ecd014d80",
    "PMC5832436.1.xml":"1e36dda329c46b494bf7811aa55bdf05a3e16264ccf07608a2b72f7b810dd9b7",
    "pcbi.1005965.s003.pdf":"34aa1ccc31c0adcfb317509f70d5a57db7732830c12f898180fe465270e800a4",
    "pcbi.1005965.s010.pdf":"3db66d067013ec26ed98faa1f4af98aaac76241f2ffe7b823e9576e394a5dba0",
}
HEADER = "id alt_count depth purity total_cn minor_cn variant_cn dbsnp_germline exac_count".split()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def fetch(name):
    folder = "PMC12597819.1/" if name.startswith("PMC125") else "PMC5832436.1/"
    with urllib.request.urlopen(BASE+folder+name, timeout=90) as r:
        data = r.read()
    check(sha256(data).hexdigest() == PINS[name], "Source digest: "+name)
    return data


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def published():
    paper = "".join(ET.fromstring(fetch("PMC12597819.1.xml")).itertext())
    check("somatic-germline-zygosity" in paper and "more than twice in the ExAC" in paper, "R012 methods")
    study = "".join(ET.fromstring(fetch("PMC5832436.1.xml")).itertext())
    check("α is set to be 0.01" in study, "Sun threshold")
    grid = []
    with pdfplumber.open(io.BytesIO(fetch("pcbi.1005965.s003.pdf"))) as pdf:
        for page in pdf.pages:
            for line in page.extract_text().splitlines():
                row = re.search(r"V=(\d+) (somatic|germline) ([\d ]+)$", line)
                if row:
                    v, origin, values = row.groups()
                    numbers = list(map(int, values.split()))
                    check(len(numbers) == 21, "S1 columns")
                    grid.append((int(v), origin, numbers))
    check(len(grid) == 35, "S1 rows")
    # Locate each row by its purity label. Only use numeric fields and the published prediction.
    estimates = []
    with pdfplumber.open(io.BytesIO(fetch("pcbi.1005965.s010.pdf"))) as pdf:
        for page in pdf.pages:
            labels = page.crop((65, 0, 123, page.height)).extract_words()
            fields = page.crop((322, 0, 486, page.height)).extract_words()
            for label in labels:
                matched = re.fullmatch(r"\d+/(\d+)%", label["text"])
                if not matched:
                    continue
                row = sorted((w["x0"], w["text"]) for w in fields if abs(w["top"]-label["top"]) < 2)
                check(len(row)==6, ("S5 columns", len(row), len(estimates)))
                af, depth, total, minor, _, prediction = [s for x,s in row]
                check(prediction in ("somatic","germline"), prediction)
                estimates.append((int(matched[1])/100, Fraction(af), int(depth), int(total), int(minor), prediction))
    check(len(estimates)==62, ("S5 rows", len(estimates)))
    return grid, estimates


def binomial(k, n, p):
    # Independent enumeration of every possible outcome using log weights normalized by their sum.
    if p == 0 or p == 1:
        return float(k == n*p)
    log_odds = math.log(p) - math.log1p(-p)
    weights = [i*log_odds-math.lgamma(i+1)-math.lgamma(n-i+1) for i in range(n+1)]
    peak = max(weights)
    probs = [math.exp(w-peak) for w in weights]
    threshold = weights[k] + math.log1p(1e-7)
    return math.fsum(v for v,w in zip(probs, weights) if w <= threshold)/math.fsum(probs)


def verify(a, root):
    grid, reported = published()

    def cli(name, rows=None, code=0):
        file, out = root/(name+".tsv"), root/name
        if rows is not None:
            with file.open("w", encoding="utf-8", newline="") as f:
                csv.writer(f, delimiter="\t").writerows([HEADER]+rows)
        p = subprocess.run([a.java, "-jar", a.jar, "tumor-origin", "assess", "--input", file,
                            "--out", out, "--no-config", "--no-log"], cwd=root, capture_output=True, timeout=90)
        check(p.returncode==code, (name,p.returncode,p.stderr[-600:]))
        if code:
            check((b"SKIP3" if code==3 else b"FAIL2") in p.stderr, name)
            check(not (out/"assessments.tsv").exists() and not (out/"hypotheses.tsv").exists(), name)
            return
        return table(out/"assessments.tsv"), table(out/"hypotheses.tsv")

    rows, targets = [], []
    for (v, origin, percentages), c in zip(grid,[c for c in range(1,6) for _ in range(2*c+1)]):
        for step, percent in enumerate(percentages):
            rows.append([len(rows),5,10,step/20,c,min(v,c-v),v,0,0])
            targets.append(("expected_"+origin,percent))
    _, hypotheses = cli("published-grid", rows)
    errors = [abs(100*float(r[field])-pct) for r,(field,pct) in zip(hypotheses,targets)]
    check(len(errors)==735 and max(errors)<=0.50000001, ("S1 rounding", len(errors), max(errors)))
    rows, ranges = [], []
    for i, (purity, freq, n, total, minor, prediction) in enumerate(reported):
        # Displayed AF has two decimal places. Check the nearest count and all compatible rounded counts.
        best = math.floor(n*freq + Fraction(1,2))
        counts = list(range(math.ceil(n*(freq-Fraction(1,200))), math.ceil(n*(freq+Fraction(1,200)))))
        check(best in counts, ("S5 count",i))
        ranges.append((len(rows),len(rows)+len(counts),len(rows)+counts.index(best),prediction))
        for k in counts:
            rows.append([len(rows),k,n,purity,total,minor,"NA","NA","NA"])
    estimates, _ = cli("publication", rows)
    stable, same, unresolved = 0, 0, 0
    for start, end, idx, expected in ranges:
        choices = {r["origin"] for r in estimates[start:end]}
        stable += len(choices)==1
        same += estimates[idx]["origin"] == expected
        unresolved += estimates[idx]["origin"] == "ambiguous"
    check((same, unresolved, stable, len(estimates)) == (51, 11, 59, 398), "S5 sensitivity results changed")

    rng = random.Random(12)
    rows = []
    for i in range(320):
        n, total = rng.randrange(50,1001), rng.randrange(1,9)
        minor = rng.randrange(total//2+1)
        v = rng.choice([minor,total-minor])
        rows.append([i,rng.randint(1,n),n,rng.randint(1,99)/100,total,minor,v,
                     rng.choice([0,0,1,"NA"]),rng.choice([0,2,3,"NA"])])
    calls, fits = cli("controls", rows)
    check(len(calls)==len(fits)==len(rows), "Test rows")
    tails = []
    origins = Counter()
    for row, call, fit in zip(rows,calls,fits):
        i,k,n,p,total,m,v,db,ex = row
        check(fit["id"] == call["id"] == str(i), "Order")
        p = Fraction(str(p))
        fractions = [(p*v+normal)/(2+p*(total-2)) for normal in (0,1-p)]
        ps, pg = [binomial(k,n,float(x)) for x in fractions]
        for kind, af, target in zip(["somatic","germline"],fractions,[ps,pg]):
            check(abs(float(fit["expected_"+kind])-float(af))<1e-14, kind)
            tails.append(abs(float(fit["p_"+kind])-target))
        origin = "ambiguous"
        if ps>0.01 and pg<=0.01:
            origin = "somatic"
        elif pg>0.01 and ps<=0.01:
            origin = "germline"
        elif max(ps,pg)<=0.01 and p>Fraction(1,5) and Fraction(3*k,2*n)<fractions[0]:
            origin = "subclonal_somatic"
        origins[origin] += 1
        check(call["origin"] == origin, (row,call,origin))
        excluded = origin=="germline" or db==1 or ex==3
        review = origin=="ambiguous" or "NA" in (db,ex)
        decision = "exclude" if excluded else "review" if review else "retain"
        check(call["decision"]==decision, (row,call,decision))
    check(max(tails)<1e-11 and len(origins)==4, (max(tails),origins))
    cli("missing",code=3)
    cli("invalid",[[1,8,6,0.4,2,1,1,0,0]],2)
    cli("bad-state",[[1,8,10,0.4,3,1,3,0,0]],2)
    return dict(jar_sha256=sha256(a.jar.read_bytes()).hexdigest(), source_sha256=PINS,
                s1_cells=len(errors), max_percentage_point_error=max(errors),
                s5_caption=63, s5_tabulated=len(reported), s5_nearest_count_agreement=same,
                s5_ambiguous=unresolved, s5_discordant=len(reported)-same-unresolved,
                s5_stable_over_af_rounding=stable, s5_possible_counts=len(estimates),
                synthetic_origins=dict(origins), binomial_tests=len(tails), max_abs_error=max(tails),
                pdfplumber=pdfplumber.__version__, upstream_runtime=False, r012_patient_data=False,
                diagnostics={"missing":3,"invalid_count":2,"invalid_state":2})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--"+key, required=True, type=lambda x: Path(x).absolute())
    args = parser.parse_args()
    check(not args.out.exists(),"Specify a new output")
    with tempfile.TemporaryDirectory(dir=args.source, prefix="sgz-check-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(result["synthetic_origins"], result["s5_nearest_count_agreement"], result["max_abs_error"])
