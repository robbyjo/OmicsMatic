# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare sample-level results with PLINK 1.9 and independently evaluate the study rules."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import random
import re
import subprocess

from mixed import prepare

HERE = Path(__file__).resolve().parent
PLINK = "efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b"


def sha(path):
    with path.open("rb") as stream:
        h = sha256()
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
        return h.hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(path):
    return [s.split() for s in path.read_text(encoding="utf-8").splitlines()]


def run(args, cwd, code=0):
    p = subprocess.run(args, cwd=cwd, timeout=420, capture_output=True,
                       env=dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1"))
    if p.returncode != code:
        raise RuntimeError(f"Expected {code}, got {p.returncode}. {p.stdout[-500:]!r} {p.stderr[-800:]!r}")
    return p


def fixture(dest, n=96):
    """Founders, nonfounders, raw haploid hets, unknown codes, missing rows and boundary loci."""
    dest.mkdir()
    generator = random.Random(193)
    fam = []
    for i in range(n):
        parents = "s0 s1" if i == 2 else "0 0"
        fam.append(f"f{i//3} s{i} {parents} {i%3+1 if i%3 < 2 else 0} {i%2+1}\n")
    (dest / "cohort.fam").write_bytes("".join(fam).encode())
    markers = []
    packed = bytearray(b"\x6c\x1b\x01")

    def add(chrom, name, pos, row):
        markers.append(f"{chrom} {name} 0 {pos} A C\n")
        for start in range(0,n,4):
            packed.append(sum(x << (2*j) for j,x in enumerate(row[start:start+4])))

    for j in range(120):
        row = generator.choices([0,2,3], [2,3,5], k=n)
        row[8] = row[3] = 2
        add("1", f"a{j}", 100000+j*10000, row)
    for j,pos in enumerate([2699520,2699521,2781479,2781480]+[4000000+i*10000 for i in range(240)]
                           +[154931043,154931044,155701382,155701383]):
        row = generator.choices([0,1,2,3], [3,1,4,5], k=n)
        for i in range(0,n,3):
            if i%12:
                row[i] = generator.choice([0,3])
        if j == 5:
            row = [0]*n
        if j == 6:
            row = [1]*n
        if j == 7:
            row = [2 if i%3 == 0 else 1 for i in range(n)]
        if j == 8:
            row = [1]*n
            row[2] = 2
        row[6] = 1  # No X observations, even after replacing a whole row above.
        add("X", f"x{j}", pos, row)
    for j in range(125):
        row = generator.choices([0,1,2,3], [2,4,1,2], k=n)
        for i in range(0,n,6):
            row[i] = 0 if j < 99 else 1
            row[i+1] = 1
            row[i+3] = 3 if j < 100 else 1
        add("Y", f"y{j}", 3000000+j*1000, row)
    (dest / "cohort.bed").write_bytes(packed)
    (dest / "cohort.bim").write_bytes("".join(markers).encode())
    (dest / "phenotype.tsv").write_bytes(("FID\tIID\tSEX\n"+"".join(
        f"f{i//3}\ts{i}\t{(i+(2 if i in (0,1,2,6) else 1))%3}\n" for i in reversed(range(n)))).encode())
    (dest / "extract.txt").write_bytes("".join(f"x{i}\n" for i in range(15,163,2)).encode())
    (dest / "reference.frq").write_bytes(("CHR SNP A1 A2 MAF NCHROBS\n"+"".join(
        f"23 x{i} " + ("C A" if i%4 == 1 else "A C") + f" {(i%13+1)/30:.8f} 204\n"
        for i in range(15,163,2))).encode())


def scenarios():
    # name, mode, original thresholds, PLINK options beyond --check-sex, Java equivalents
    return [
        ("defaults","x",[],[],[]),
        ("p203","ycount",[".2",".8"],[],["--female-max-f",".2","--male-min-f",".8"]),
        ("y-bounds","ycount",[".35",".72","9","100"],[],
         ["--female-max-f",".35","--male-min-f",".72","--female-max-y","9","--male-min-y","100"]),
        ("y-only","y-only",[],[],[]),
        ("y-gap","y-only",["1","99"],[],["--female-max-y","1","--male-min-y","99"]),
        ("all","x",[],["--nonfounders"],["--nonfounders","true"]),
        ("original-order","x",[],["--keep-allele-order"],["--keep-allele-order","true"]),
        ("prior","x",[],["--maf-succ"],["--maf-succ","true"]),
        ("external","x",[],["--extract","extract.txt","--read-freq","reference.frq"],
         ["--extract","extract.txt","--read-freq","reference.frq"]),
    ]


EUR = {"bed": "cd41d2433e4fbad44a32ecb27b194ac32b923862b2e1cb5e490d31cfc785c2e2",
       "bim": "8b1826572c068b61613b4729e288cf581217c18b7b4b0d83e4d33f88edfb36cf",
       "fam": "82d0ebc2f4e6f0c150a86652fab9ee078ccd0ce8e2efde956df1255db748f0dc"}


def compare(prefix, dest, original, log):
    # Require identical original fields (including rendered F) modulo whitespace.
    source = table(original)
    result = table(dest/"plink.sexcheck")
    people = table(prefix.with_suffix(".fam"))
    assert result == source and len(source) == len(people)+1
    header = source[0]
    audit = rows(dest/"samples.tsv")
    assert len(audit) == len(people)
    for subject, fields, entry in zip(people, source[1:], audit, strict=True):
        assert fields[:3] == [subject[0], subject[1], subject[4]]
        for key, field in zip(header, fields, strict=True):
            if key != "F":
                assert entry[key] == field
            elif field == "nan":
                assert entry[key] == "NA" and entry["REASON"] == "NO_OBSERVED_X"
            else:
                assert math.isclose(float(entry[key]), float(field), rel_tol=.000501)
    counts = Counter()
    with (dest/"variants.tsv").open(encoding="utf-8") as stream:
        for record in csv.DictReader(stream, delimiter="\t"):
            counts[record["decision"]] += 1
    # PLINK spells a zero count "no problems" and can wrap the summary.
    log = b" ".join(log.split()).replace(b"no problems detected", b"0 problems detected")
    m = re.search(rb"(\d+) Xchr and (\d+) Ychr variant\(s\) scanned, (\d+) problem", log)
    assert m and tuple(map(int,m.groups())) == (counts["USED"],counts["Y_COUNT"],
                                                sum(s["STATUS"] == "PROBLEM" for s in audit))
    return dict(samples=len(people), fields=len(people)*len(header), markers=counts,
                reasons=Counter(s["REASON"] for s in audit), unequal_report_fields=0)


def full_precision(prefix, dest):
    # Recompute on the mixed and synthetic default panels without PLINK's global-offset trick.
    people = table(prefix.with_suffix(".fam"))
    n = len(people)
    data = prefix.with_suffix(".bed").read_bytes()
    assert data[:3] == b"\x6c\x1b\x01"
    size = (n+3)//4
    expected = [[] for _ in people]
    observed = [0]*n
    y = [0]*n
    for j, marker in enumerate(table(prefix.with_suffix(".bim"))):
        code = [(data[3+size*j+i//4] >> (2*(i%4))) & 3 for i in range(n)]
        if marker[0] in ("24","Y"):
            y = [count+int(g!=1) for count,g in zip(y,code)]
            continue
        if marker[0] not in ("X","23") or not 2699520<int(marker[3])<154931044:
            continue
        copies = []
        for g, subject in zip(code,people):
            if g == 1 or subject[2:4] != ["0","0"]:
                continue
            if subject[4] == "1":
                if g!=2:
                    copies.append(int(g==3))
            else:
                copies.extend({0:[0,0],2:[1,0],3:[1,1]}[g])
        p = sum(copies)/len(copies) if copies else .5
        if not 1e-8 <= p <= 1-1e-8:
            continue
        for i,g in enumerate(code):
            if g!=1:
                expected[i].append(2*p*(1-p))
                observed[i] += int(g==2)
    delta = 0.
    for i, entry in enumerate(rows(dest/"samples.tsv")):
        assert int(entry["X_CALLED"]) == len(expected[i]) and int(entry["X_HET"]) == observed[i]
        if entry["YCOUNT"] != "NA":
            assert int(entry["YCOUNT"]) == y[i]
        if not expected[i]:
            assert entry["F"] == "NA"
        else:
            d = math.fsum(expected[i])
            delta = max(delta, abs(1-observed[i]/d - float(entry["F"])))
    assert delta < 1e-10, delta
    return delta


def p210(folder, dest):
    reported = {(r["FID"],r["IID"]):int(r["SEX"]) for r in rows(folder / "phenotype.tsv")}
    flags = rows(dest / "p210-review.tsv")
    differences = 0
    for item, audit in zip(flags,rows(dest / "samples.tsv"),strict=True):
        pair = (item["FID"], item["IID"])
        assert pair == (audit["FID"],audit["IID"])
        sex = reported.pop(pair)
        differences += int(str(sex) != audit["PEDSEX"])
        f = math.nan if audit["F"]=="NA" else float(audit["F"])
        y = int(audit["YCOUNT"])
        assert str(sex)==item["SEX"] and audit["F"]==item["F"] and audit["YCOUNT"]==item["YCOUNT"]
        predicates = [sex==0,sex==2 and f>=.6,sex==1 and f<.6,f>.6 and y<100]
        assert [item[key] for key in ("UNKNOWN_SEX","FEMALE_HIGH_F","MALE_LOW_F","LOW_Y")] == [
            str(flag).lower() for flag in predicates]
        expected = "UNRESOLVED" if math.isnan(f) else "NO_FLAG"
        assert item["DECISION"] == ("FLAG_EXCLUSION" if any(predicates) else expected)
    assert not reported and differences == 4
    assert flags[0]["DECISION"]=="NO_FLAG" and flags[0]["SEX"]=="2"
    assert flags[6]["F"]=="NA" and flags[6]["DECISION"]=="UNRESOLVED"
    manifest = (dest/"manifest.yaml").read_text(encoding="utf-8").splitlines()
    assert f"p210_sex_differences: {differences}" in manifest
    assert f"p210_exclusion_flags: {sum(s['DECISION']=='FLAG_EXCLUSION' for s in flags)}" in manifest
    return Counter(r["DECISION"] for r in flags)


SPARK = r"""
h <- read.table("original.het",header=TRUE,check.names=FALSE,colClasses="character")
s <- read.table("defaults.sexcheck",header=TRUE,colClasses="character")
n <- as.numeric(h[["N(NM)"]])
fraction <- (n-as.numeric(h[["O(HOM)"]]))/n
z <- (fraction-mean(fraction))/sd(fraction)
a <- subset(h, abs(z)>3)[,1:2]
b <- subset(s, STATUS=="PROBLEM")[,1:2]
write.table(unique(rbind(a,b)), "union.tsv", sep="\t", row.names=FALSE, quote=FALSE)
writeLines(sprintf("%.17g", z), "z.txt")
"""


def spark(rscript, folder, dest):
    (folder/"check.R").write_bytes(SPARK.encode())
    run([rscript,"--vanilla","check.R"],folder)
    assert table(folder/"union.tsv") == table(dest/"spark-flagged.tsv")
    rates = rows(dest/"spark-review.tsv")
    reference = (folder/"z.txt").read_text().splitlines()
    delta = max(abs(float(x)-float(r["Z"])) for x,r in zip(reference,rates,strict=True))
    assert delta < 1e-12
    both = sum(r["HET_SCREEN"]=="OUTLIER" and r["SEX_STATUS"]=="PROBLEM" for r in rates)
    count = sum(r["HET_SCREEN"]=="OUTLIER" for r in rates)
    assert 0 < both < count
    return dict(heterozygosity=count, overlap=both, union=len(table(folder/"union.tsv"))-1, max_z_error=delta)



Y_SHA = "971a7411ac67b413b221842e89c09eccf59d5ddb62a0b7f386725b2c40c4e4cf"


def matched_xy(panel, source, destination):
    """Keep exactly the overlap. Never create a missing-Y row for an absent participant."""
    import gzip
    assert sha(source)==Y_SHA
    destination.mkdir()
    fam = table(panel/"cohort.fam")
    bim = table(panel/"cohort.bim")
    packed = (panel/"cohort.bed").read_bytes()
    assert len(fam)==100 and len(bim)==950 and len(packed)==3+25*len(bim)
    bed = bytearray(packed[:3])

    def append(calls):
        assert len(calls)==53
        for i in range(0,len(calls),4):
            bed.append(sum(v << (2*j) for j,v in enumerate(calls[i:i+4])))

    with gzip.open(source,"rt",encoding="ascii") as vcf:
        names = next(s for s in vcf if s.startswith("#CHROM")).split()[9:]
        assert len(names)==len(set(names))==1233
        keep = [i for i,p in enumerate(fam) if p[1] in names]
        assert keep==[i for i,p in enumerate(fam) if p[4]=="1"] and len(keep)==53
        columns = [9+names.index(fam[i][1]) for i in keep]
        for j in range(len(bim)):
            append([(packed[3+25*j+i//4] >> (2*(i%4))) & 3 for i in keep])
        counts = [0]*len(keep)
        positions = set()
        for row in vcf:
            fields = row.split()
            if fields[6]!="PASS" or not all(a in ("A","C","G","T") for a in fields[3:5]):
                continue
            assert fields[0]=="Y" and fields[8]=="GT" and len(fields)==1242
            assert fields[1] not in positions
            positions.add(fields[1])
            # A1 is ALT. A raw haploid reference call is encoded as the A2 homozygote.
            calls = [{"0":3,"1":0,".":1}[fields[i]] for i in columns]
            counts = [total+int(g!=1) for total,g in zip(counts,calls)]
            append(calls)
            bim.append(["Y","Y:"+fields[1],"0",fields[1],fields[4],fields[3]])
    assert len(positions)==60505 and sum(60505-v for v in counts)==5129
    (destination/"cohort.bed").write_bytes(bed)
    for ext,data in (("fam",[fam[i] for i in keep]),("bim",bim)):
        (destination/("cohort."+ext)).write_bytes("".join("\t".join(r)+"\n" for r in data).encode())
    return counts


def verify(args):
    out = args.out.resolve()
    out.mkdir(mode=0o700)
    plink, jar, r = args.plink.resolve(), args.jar.resolve(), args.rscript.resolve()
    assert sha(plink) == PLINK
    eur = args.eur.resolve()
    for extension, expected in EUR.items():
        assert sha(eur.with_suffix("."+extension)) == expected
    panel = out/"mixed"
    source = prepare(args.genesis.resolve(), r, plink, panel)
    controls = {}
    negative = {}

    def upstream(cwd, prefix, name, *tokens):
        return run([plink,"--bfile",prefix,"--out",name,"--threads","1","--memory","256",*tokens],cwd).stdout

    def java(cwd, prefix, name, *tokens, code=0):
        dest = out/(name+"-java")
        p = run([args.java,"-jar",jar,"plink-tools","--task","check-sex","--bfile",prefix,
                 "--genome-build","GRCh37","--out",dest,"--no-config","--no-log",*tokens],cwd,code)
        assert json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == code
        assert not (dest/"work").exists()
        if code:
            marker = "FAIL2" if code==2 else "SKIP3"
            assert marker.encode() in p.stderr and marker in (dest/"WARNINGS.md").read_text(encoding="utf-8")
            assert not list(dest.glob("*.tsv")) and not (dest/"plink.sexcheck").exists()
            negative[name] = marker
        return dest

    folder = out/"synthetic"
    fixture(folder)
    upstream(folder, "cohort","split","--keep-allele-order","--split-x","hg19","--make-bed")
    upstream(folder, "split","original","--het")
    for name,mode,thresholds,extras,options in scenarios():
        tokens = [] if mode=="x" else [mode]
        log = upstream(folder,"split",name,"--check-sex",*tokens,*thresholds,*extras)
        if name=="defaults":
            options += ["--spark-het","original.het"]
        if name=="p203":
            options += ["--p210-sex","phenotype.tsv"]
        dest = java(folder,"cohort",name,"--mode",mode,*options)
        check = compare(folder/"cohort",dest,folder/(name+".sexcheck"),log)
        if name=="defaults":
            check["spark"] = spark(r,folder,dest)
        if name=="p203":
            check["p210"] = p210(folder,dest)
            check["max_f_error"] = full_precision(folder/"cohort",dest)
        controls[name] = check
        print(name,check,flush=True)

    for name,prefix,n in [("mixed-x",panel/"cohort",100),("eur-x",eur,263)]:
        log = upstream(out,prefix,name,"--check-sex")
        dest = java(out,prefix,name)
        check = compare(prefix,dest,out/(name+".sexcheck"),log)
        assert check["samples"]==n
        if n==100:
            check["max_f_error"] = full_precision(prefix,dest)
        controls[name]=check
        print(name,check,flush=True)
    xy = out/"matched"
    counts = matched_xy(panel,args.chr_y,xy)
    for name,mode,thresholds,flags in [
            ("matched-xy","ycount",[".2",".8"],[]),
            ("matched-y","y-only",["0","60400"],["--male-min-y","60400"])]:
        log = upstream(xy,"cohort",name,"--check-sex",mode,*thresholds)
        dest = java(xy,"cohort",name,"--mode",mode,*flags)
        check = compare(xy/"cohort",dest,xy/(name+".sexcheck"),log)
        assert [int(row["YCOUNT"]) for row in rows(dest/"samples.tsv")]==counts
        check.update(minimum_y=min(counts),maximum_y=max(counts),missing_y=5129)
        controls[name]=check
        print(name,check,flush=True)
    java(folder,"missing","missing",code=3)
    java(folder,"cohort","too-large","--maximum-cells","95",code=2)
    java(folder,"cohort","bad-bounds","--female-max-f",".8","--male-min-f",".2",code=2)
    java(folder,panel/"cohort","no-y","--mode","y-only",code=2)
    (folder/"bad.tsv").write_bytes(b"FID\tIID\tSEX\nf0\ts0\t1\n")
    java(folder,"cohort","roster","--mode","ycount","--p210-sex","bad.tsv",code=2)
    result = dict(controls=controls,checks=negative,printed_fields=sum(d["fields"] for d in controls.values()),
                  compared_rows=sum(d["samples"] for d in controls.values()),historical_cohort_reproduced=False,
                  plink_sha256=PLINK,reference_sha256=sha(HERE/"mixed.py"),verifier_sha256=sha(Path(__file__)),
                  mixed=source,eur_sha256=EUR,public_y_genotypes=True,y_sha256=Y_SHA)
    (out/"checked.json").write_text(json.dumps(dict(jar_sha256=sha(jar),validation=result),indent=2)+"\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python without -O so that validation checks are enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--example",action="store_true",help="Only create a synthetic example")
    parser.add_argument("--java",default="java")
    for key in ("plink","jar","rscript","genesis","eur","chr-y"):
        parser.add_argument("--"+key,type=Path)
    options = parser.parse_args()
    if options.example:
        fixture(options.out)
    else:
        if not all((options.plink,options.jar,options.rscript,options.genesis,options.eur,options.chr_y)):
            parser.error("Supply --jar --plink --rscript --genesis --eur --chr-y for comparison with the original software")
        verify(options)
