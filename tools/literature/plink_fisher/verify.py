#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify P097 selected tables and compare both models on independent paired genotype panels."""
import argparse
from collections import Counter, defaultdict
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import urllib.error
import urllib.request
from xml.etree import ElementTree as ET
import zipfile
from original import ARCHIVE, ARCHIVE_SHA256, PLINK_SHA256, VERSION, original, panel, require, rows, sha, write

BOOK = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695657.1/41588_2025_2413_MOESM10_ESM.xlsx"
DIGEST = "7214c9fb3b735de3962b65cafa27668ada0461ed1475c2856f3b58ab939775c8"


def test_scan(base, cmd, plink, protein, keep):
    traits = panel(base,protein)
    options = ["--bfile",base/"test","--out",base/"native"]
    if keep:
        options.extend(["--keep-allele-order","true"])
    if protein:
        options.extend(["--missingness",base/"flags.tsv"])
    subprocess.run([*cmd,*options],check=True)
    dest = base/"native"
    require(json.loads((dest/"analysis-status.json").read_text())["exit_code"]==0,"Java failed")
    passed = [r["trait"] for r in rows(dest/"traits.tsv") if r["status"]=="TESTED"]
    require(passed == traits,"Trait admission or order")
    results = list(rows(dest/"results.tsv"))
    checked = 0
    flips = 0
    original_hashes = {}
    for k,trait in enumerate(traits):
        ref,h = original(plink,base,protein,k,keep)
        original_hashes[trait] = h
        for r in results:
            if r["trait"] != trait:
                continue
            flips += r["a1_swapped"]=="true"
            a,b,c,d,e,f = [int(r[col]) for col in
                           ["case_11","case_12","case_22","control_11","control_12","control_22"]]
            for model,case,control in [("DOM",f"{a+b}/{c}",f"{d+e}/{f}"),
                                       ("REC",f"{a}/{b+c}",f"{d}/{e+f}")]:
                expected = ref.pop((r["snp"],model))
                got = (r["chr"],r["a1"],r["a2"],case,control)
                why = f"{trait} {r['snp']} {model}"
                require(got==expected[:5],f"Counts {why} {got} vs {expected}")
                p = float(r[model.lower()+"_p"])
                require(float(format(p,".4g"))==float(expected[5]),f"P {why} {p} vs {expected[5]}")
                checked += 1
            left,right = (float(r[m+"_log_p"]) for m in ["dom","rec"])
            require(min(left,right)==float(r["log_p"]),"Minimum")
            require(r["model"]==("DOM" if left<right else "REC" if left>right else "TIE"),"Label")
        require(not ref,"Missing result")
    require(checked==2*len(results) and checked>0 and ((flips==0)==keep),"Incomplete scan")
    if protein:
        lead = list(rows(dest/"leads.tsv"))
        targets = {(r["protein"],r["chr"],int(r["bp"])) for r in lead}
        require(targets=={("P1","1",100),("P1","1",10000101),("P1","2",100),("P2","1",10000102)},
                f"Lead boundary {targets}")
        require(any(r["trait"]=="P1|NP2" and r["chr"]=="2" for r in lead),"Cross-run selection")
    return dict(tests=checked,swapped_rows=flips,traits=traits,original_reports=original_hashes,
                leads=len(lead) if protein else None,
                hashes={p.name:sha(p) for p in dest.glob("*.tsv")})


def sheet(book, name):
    with zipfile.ZipFile(io.BytesIO(book)) as z:
        idx = [s.get("name") for s in ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")].index(name)+1
        strings = ["".join(t.text or "" for t in e.findall(".//{*}t"))
                   for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        elements = ET.fromstring(z.read(f"xl/worksheets/sheet{idx}.xml"))
        for row in elements.findall(".//{*}sheetData/{*}row"):
            fields = {}
            for cell in row.findall("{*}c"):
                v = cell.findtext("{*}v")
                if v is None:
                    continue
                col = cell.get("r").rstrip("0123456789")
                fields[col] = strings[int(v)] if cell.get("t") == "s" else v
            yield int(row.get("r")),fields


def exact(a,b,c,d):
    # Hypergeometric weights with integer arithmetic, including exact ties.
    n, first, cases = a+b+c+d, a+c, a+b
    low, high = max(0,cases-(n-first)), min(cases,first)
    observed = math.comb(first,a)*math.comb(n-first,b)
    weight = math.comb(first,low)*math.comb(n-first,cases-low)
    total = 0
    for j in range(low,high+1):
        if weight <= observed:
            total += weight
        if j < high:
            weight = weight*(first-j)*(cases-j)//((j+1)*(n-first-cases+j+1))
    return total / math.comb(n,cases)


def study(base, cmd, local):
    if local:
        book = local.read_bytes()
    else:
        with urllib.request.urlopen(BOOK, timeout=120) as f:
            book = f.read(20069448)
    require(len(book)==20069447 and hashlib.sha256(book).hexdigest()==DIGEST,"Source workbook changed")
    table = dict(sheet(book,"ST16"))
    require([table[3][k] for k in "STUVWX"]==
            ["Fisher P","MODEL","A1 & missing","A2 & missing","A1 & detected","A2 & detected"],"ST16 header")
    data = []
    models = Counter()
    split = defaultdict(dict)
    loci = defaultdict(list)
    zero = 0
    for i in range(4,790):
        r = table[i]
        model = r["T"]
        cells = [int(r[k]) for k in "UVWX"]
        a,b,c,d = cells
        require((a+b,c+d,a+b+c+d)==tuple(int(r[k]) for k in ("Y","Z","AA")),f"Totals {i}")
        require(math.isclose((a+b)/sum(cells),float(r["AB"]),rel_tol=1e-12),f"Missingness {i}")
        zero += 0 in cells
        models[model] += 1
        loci[r["A"]].append((r["B"],float(r["S"])))
        key = r["P"],r["Q"],r["R"],r["AA"]
        split[key].setdefault(model,set()).add(a+c)
        data.append((str(i),model,*cells))
    require(models=={"DOM":461,"REC":325} and zero==6 and len(loci)==520,"Inventory")
    for group in loci.values():
        require([p for label,p in group if label=="SENTINEL"] == [min(p for _,p in group)],"Sentinel")
    both = [s for s in split.values() if len(s)==2]
    require(len(both)==8 and all(min(s["DOM"])>max(s["REC"]) for s in both),"First-bin orientation")
    path = base/"ST16.tsv"
    write(path,[["id","model","case_a1","case_a2","control_a1","control_a2"],*data])
    dest = base/"study"
    subprocess.run([*cmd,"--tables",path,"--out",dest],check=True)
    report = dest/"tables.tsv"
    worst = 0.0
    for rec,record in zip(rows(report),data,strict=True):
        i,model,*cells = record
        p = float(rec["p"])
        oracle = exact(*cells)
        error = abs(p/oracle-1)
        worst = max(worst,error)
        require(rec["id"]==i and rec["model"]==model and error<1e-11 and
                abs(float(rec["log_p"])-math.log(oracle))<1e-10, f"Exact comparison ST16 row {i}")
        require(float(format(p,".4g"))==float(table[int(i)]["S"]),f"Published value ST16 row {i}")
    return dict(workbook=BOOK,sha256=DIGEST,models=dict(models),zero_cells_tables=zero,rows=len(data),
                loci=len(loci),paired_margins=len(both),max_relative_error=worst,output=sha(report),input=sha(path))


def main(args):
    args.out.mkdir(parents=True,exist_ok=False)
    plink = args.plink.resolve()
    require(sha(plink)==PLINK_SHA256,"Expected official PLINK Windows 1.90b7.1")
    version = subprocess.check_output([plink,"--version"],text=True).strip()
    require(version==VERSION,"Wrong PLINK version")
    cmd = [args.java,"-jar",args.jar,"plink-tools","--task","model-fisher"]
    result = dict(jar_sha256=sha(args.jar),verifier_sha256=sha(Path(__file__)),
                  source_sha256=sha(Path(__file__).with_name("original.py")),version=version,
                  original=PLINK_SHA256,archive=ARCHIVE,archive_sha256=ARCHIVE_SHA256,panels={})
    result["study"] = study(args.out,cmd,args.workbook)
    for key in ["fam","protein"]:
        for keep in [False,True]:
            name = key + ("-keep" if keep else "")
            result["panels"][name] = test_scan(args.out/name,cmd,plink,key=="protein",keep)
    panel_dir = args.out/"protein"
    dest = args.out/"threshold"
    subprocess.run([*cmd,"--bfile",panel_dir/"test","--missingness",panel_dir/"flags.tsv",
                    "--max-p","5e-12","--out",dest],check=True)
    before = list(rows(panel_dir/"native/results.tsv"))
    selected = list(rows(dest/"results.tsv"))
    require(selected == [r for r in before if float(r["p"])<=5e-12] and 0<len(selected)<len(before),"Filter")
    require(sha(dest/"leads.tsv")==sha(panel_dir/"native/leads.tsv"),"Filter changed lead selection")
    result["selection"] = dict(rows=len(selected),results=sha(dest/"results.tsv"),leads=sha(dest/"leads.tsv"))
    require(sha(args.jar)==result["jar_sha256"] and sha(plink)==PLINK_SHA256,"Software changed")
    (args.out/"comparison.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n",encoding="utf8")
    print("Verified",sum(v["tests"] for v in result["panels"].values()),"PLINK tests and 786 ST16 rows.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java",default="java")
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--plink",type=Path,required=True)
    parser.add_argument("--workbook",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    try:
        main(parser.parse_args())
    except (FileNotFoundError,PermissionError,urllib.error.URLError) as e:
        print(f"SKIP3. {e}. Restore runtimes and public data access. Retry in a new directory.",file=sys.stderr)
        sys.exit(3)
    except Exception as e:
        print(f"FAIL2. {e}. Check versions, input hashes and comparisons. Discard partial results.",file=sys.stderr)
        sys.exit(2)
