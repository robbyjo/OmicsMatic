"""Offline comparison of factorial with R and source workbooks. No download or installation."""
import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

try:
    from openpyxl import load_workbook
except ImportError:
    print("SKIP3. Install openpyxl for the reference check.", file=sys.stderr)
    sys.exit(3)

HERE = Path(__file__).resolve().parent


def sources():
    return {
        "41586_2025_9807_MOESM11_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823425.1/41586_2025_9807_MOESM11_ESM.xlsx",
            "5195d5c90963c0e9e7742b9b00c8acb3d6ce1885c875f47c035ed7012773490f"
        ],
        "41586_2026_10964_MOESM8_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC13668712.1/41586_2026_10964_MOESM8_ESM.xlsx",
            "b04e537c72b3dbc4bc7b0e6a6f6a9427fc5dbb371dacffb689c7dc0856131136"
        ],
        "41586_2024_8348_MOESM9_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12222023.1/41586_2024_8348_MOESM9_ESM.xlsx",
            "056ee60e9b7b2b3bf8cee4739fede53e6165352a9f471e2a51c455d76e99124c"
        ],
        "41586_2024_8348_MOESM10_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12222023.1/41586_2024_8348_MOESM10_ESM.xlsx",
            "05bb23f20dfb7083090e22f995bb7c1770e56752d9a4977a76f77da24e176ea2"
        ],
        "41586_2024_8348_MOESM11_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12222023.1/41586_2024_8348_MOESM11_ESM.xlsx",
            "a59f59aab6a63741cbc86a6549f8a698bf9b3b9c20d7ac12061c058672a5ccbd"
        ],
        "41586_2024_8348_MOESM12_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12222023.1/41586_2024_8348_MOESM12_ESM.xlsx",
            "48283399577f5db357e02da792d7a577d6b0e0ba9f5ed339800b28530c0ce244"
        ]
    }


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(p, names, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(names.split())
        w.writerows(rows)


def read(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def prepare(d, source):
    books = {}
    for name in sources():
        key = re.search(r"(\d+)_MOESM(\d+)", name)
        books[key.groups()] = load_workbook(source/name, data_only=True, read_only=True)
    expected, modes, counts = {}, {}, {}
    def ordinary(tag, data, compare="cells", adjust="tukey", ss="III"):
        write(d/(tag+".tsv"), "id A B value",
              [(i+1,"a"+str(a),"b"+str(b),v) for i,(a,b,v) in enumerate(data)])
        modes[tag] = ["--compare",compare,"--adjust",adjust,"--ss",ss]
        counts[tag] = len(data)

    for number, sheet, tag in [("9","1h","fig1h"), ("10","2c","fig2c"), ("11","3d","fig3d")] + [
            ("12",name,"fig"+name.replace(" ","_")) for name in books["8348","12"].sheetnames
            if not name.startswith("4a")]:
        rows = list(books["8348",number][sheet].values)
        if number == "9":
            data = [(i,j,r[j+1]) for i,r in enumerate(rows[1:5]) for j in range(5)]
            ordinary(tag,data,"B")
            modes[tag] += ["--model","additive"]
            ss = [rows[i][1] for i in (17,18,19)]
            pairs = [(r[6],r[10]) for r in rows[15:25]]
        else:
            if number == "12":
                start = [j for j,x in enumerate(rows[0]) if x is not None]
                require(len(start)==2 and start[0]==1, tag)
                data = [(i,int(j>=start[1]),v) for i,r in enumerate(rows[1:3])
                        for j,v in enumerate(r) if j>0 and v is not None]
                if tag == "fig4g_running_duration":
                    require(rows[1][8:15] == rows[2][8:15], "Recheck 4g duplicated block")
                col = 0
            else:
                data = [(j//2,j%2,r[j]) for j in range(4) for r in rows[1:] if r[j] is not None]
                col = 5
            require(all(type(x[2]) in (float,int) for x in data), tag)
            ordinary(tag,data)
            top = next(i for i,r in enumerate(rows) if r[col]=="ANOVA table")
            ss = [rows[top+i][col+1] for i in (2,3,1,4)]
            require(int(rows[top+4][col+2])==len(data)-4, tag)
            i,j = next((i,j) for i,r in enumerate(rows) for j,v in enumerate(r) if "Tukey" in str(v))
            pairs = [(r[j+1],r[j+5]) for r in rows[i+2:i+8]]
        expected[tag] = dict(ss=ss, pairs=pairs)
    require(len(expected)==13, "P006 worksheet count")
    for compare, adj, ss, tag in [("cells","sidak","I","seq"),("cells","bonferroni","II","adj"),
                                  ("A","tukey","III","marginal"),("A-within-B","tukey","III","simple"),
                                  ("cells","none","III","raw")]:
        ordinary(tag,[(a,b,2*a-b+0.7*a*b+i**2/5) for a in range(3) for b in range(2)
                      for i in range(3+a+b)],compare,adj,ss)
    (d/"ordinary.txt").write_text("".join(tag+"\n" for tag in modes))
    for tag, start in [("fig5s",[1,12,23]),("fig5t",[1,12])]:
        sh = books["10964","8"]["Fig. 5"+tag[-1]]
        data = []
        for r in sh.iter_rows(min_row=3,max_row=7,max_col=34,values_only=True):
            for a, first in enumerate(start):
                for j,v in enumerate(r[first:first+11]):
                    if v is not None:
                        require(type(v) in (int,float), tag)
                        data.append((f"s{a}.{j}", f"a{a}", "t"+str(r[0]), v))
        require(len(data)==(140 if tag=="fig5s" else 95), tag)
        counts[tag] = len(data)
        write(d/(tag+".tsv"),"subject A B value", data)
    # Retain literal non-detects. No subject identifiers are inferred for this negative check.
    sh = books["9807","11"]["Fig. 2F"]
    missing = [(i*16+j, "a"+str(int(j>=7)), "t"+str(i), v)
               for i,r in enumerate(sh.iter_rows(min_row=2,max_row=6,max_col=17,values_only=True))
               for j,v in enumerate(r[1:])]
    require(sum(v=="n/d" for *_,v in missing)==5, "Check P051 markers")
    write(d/"fig2f.tsv","id A B value",missing)
    for book in books.values():
        book.close()
    for tag,p in [("letters",[[1,.007,.8,.008],[.007,1,.6,.2],[.8,.6,1,.009],[.008,.2,.009,1]]),
                  ("threshold",[[1,.05,.049],[.05,1,.07],[.049,.07,1]])]:
        levels = list("ABCD"[:len(p)])
        write(d/(tag+".tsv"),"level "+" ".join(levels),[[x]+v for x,v in zip(levels,p)])
    return expected, modes, counts


def matches(x, printed, probability=False):
    # P values are reported at four decimal places, effects at four significant figures.
    if str(printed)[0] in "<>":
        bound = float(printed[1:])
        return x < bound if printed[0]=="<" else x > bound
    y = float(printed)
    step = 1e-4 if probability else 10**(math.floor(math.log10(abs(y)))-3) if y else 0
    return abs(x-y) <= step*.5001 + 1e-12


def paper_check(terms, pairs, reference):
    mismatches = []
    def check(key, actual, printed, p=False):
        if not matches(float(actual),printed,p):
            mismatches.append(dict(quantity=key,calculated=float(actual),published=printed))
    require(len(terms)+1==len(reference["ss"]) and len(pairs)==len(reference["pairs"]), "Shape")
    for r,v in zip(terms,reference["ss"]):
        check("SS "+r["term"],r["ss"],v)
    check("SS residual",terms[0]["error_ss"],reference["ss"][-1])
    for r,(diff,p) in zip(pairs,reference["pairs"]):
        key = r["first"]+" - "+r["second"]
        check(key,r["estimate"],diff)
        check(key+" adjusted p",r["adjusted"],p,True)
    return dict(checked=len(terms)+1+2*len(pairs), discrepancies=mismatches)

def compare(args, d, jar, expected, modes, counts):
    checks, paper = {}, {}

    def run(tag, mode, data, *opts, status=0):
        target = d/("java-"+tag)
        cmd = [args.java,"-jar",jar,"factorial",mode,"--input",d/(data+".tsv"),
               *opts,"--out",target,"--no-log","--no-config"]
        ret = subprocess.run(cmd, cwd=d, timeout=150, capture_output=True, text=True)
        require(ret.returncode==status,(tag,ret.returncode,ret.stderr[-320:]))
        if status:
            require("FAIL2" in ret.stderr and not list(target.glob("*.tsv")), tag)
        return target

    def numerical(target, table, ref):
        x = read(target/(table+".tsv"))
        y = read(d/(ref+".tsv"))
        require(len(x)==len(y)>0, ref)
        values, worst = 0, 0
        for r, s in zip(x,y):
            for col,v in s.items():
                if col=="term":
                    require(r[col]==v, (ref, col))
                    continue
                a,b = float(r[col]),float(v)
                err = abs(a-b)/max(1,abs(b))
                tol = 2e-6 if col in ("lower","upper","adjusted") else 1e-8
                require(math.isfinite(err) and err<=tol,(ref,col,a,b,err))
                worst = max(err,worst)
                values += 1
        checks[ref] = dict(values=values,max_scaled_error=worst)
        return x

    for tag,opts in modes.items():
        target = run(tag,"ordinary",tag,*opts)
        terms = numerical(target,"anova",tag+"-anova")
        pairs = numerical(target,"pairs",tag+"-pairs")
        if tag in expected:
            paper[tag] = paper_check(terms,pairs,expected[tag])
    for tag in ("fig5s","fig5t"):
        for method in ("gg","none"):
            ref = tag+"-"+method
            target = run(ref,"repeated",tag,"--correction",method)
            numerical(target,"anova",ref)
    target = run("cov","contrasts","estimates","--df",(d/"df.txt").read_text().strip(),
                 "--covariance",d/"cov.tsv")
    numerical(target,"pairs","correlated-pairs")
    for tag in ("letters","threshold"):
        target = run(tag,"letters",tag)
        require(read(target/"letters.tsv")==read(d/(tag+"-reference.tsv")),tag)
    run("unresolved","ordinary","fig2f",status=2)
    return dict(checks=checks, counts=counts, fig2f_non_detects=5, fig2f_admitted=False,
                letters_exact=2, workbook=paper, workbook_compared=sum(c["checked"] for c in paper.values()),
                workbook_discrepancies=sum(len(c["discrepancies"]) for c in paper.values()),
                numeric_values=sum(c["values"] for c in checks.values()))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source","jar","out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    source, jar = args.source.resolve(), args.jar.resolve()
    files = {}
    for name, (url, sha) in sources().items():
        path = source/name
        require(digest(path) == sha, f"Restore original {name} from {url}")
        files[name] = dict(url=url, bytes=path.stat().st_size, sha256=sha)
    results = dict(jar_sha256=digest(jar), inputs=files)
    with tempfile.TemporaryDirectory() as directory:
        d = Path(directory)
        expected, modes, counts = prepare(d, source)
        subprocess.run([args.rscript, "--vanilla", HERE/"reference.R", source], check=True, cwd=d, timeout=240)
        results["reference_runtime"] = (d/"runtime.txt").read_text().splitlines()
        results.update(compare(args, d, jar, expected, modes, counts))
    for name, record in files.items():
        require(digest(source/name) == record["sha256"], "Input changed during test")
    require(digest(jar) == results["jar_sha256"], "JAR changed")
    report = json.dumps(results, allow_nan=False, ensure_ascii=False, indent=2)
    with args.out.open("x", encoding="utf8") as f:
        f.write(report+"\n")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the missing file or install the required runtime.", exc, file=sys.stderr)
        sys.exit(3)
    except subprocess.CalledProcessError as exc:
        if exc.returncode == 3:
            sys.exit(3)
        print("FAIL2. Check reference or Java command output.", exc, file=sys.stderr)
        sys.exit(2)
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        print("FAIL2. Check inputs, runtime and output path.", exc, file=sys.stderr)
        sys.exit(2)
