#!/usr/bin/env python3
"""Qualify original ped-sim binaries and the packaged wrapper on human genetic maps and phased founder data."""
import argparse
import collections
import gzip
import hashlib
import json
import re
import subprocess
from pathlib import Path

from original_references import DIGESTS

PANEL_SHA = "56edb13c187d0038f5aafaed5082f154888bf3751275183d846ff21269c458cd"
VERSIONS = ("1.4", "1.1.16")
FAMILY = "def nuclear 32 2\n1 1 1\n2 2 1\n"
GENOTYPE_FAMILY = FAMILY.replace("32", "4")


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def prepare(ref, work):
    for name, expected in {**DIGESTS, "eur-matched.vcf.gz": PANEL_SHA}.items():
        if digest(ref / name) != expected:
            raise ValueError("Wrong reference input: " + name)
    (work / "human.def").write_text(FAMILY)
    (work / "genotype.def").write_text(GENOTYPE_FAMILY)
    (work / "inbreeding.def").write_text("def relatives 4 3\n1 1 1\n2 1 2\n3 1 1 1:1_2\n")
    with (ref / "refined_mf.simmap").open() as source, (work / "chr3.map").open("x") as out:
        for line in source:
            if line.startswith("3\t"):
                out.write(line)
    (work / "chr3.intf").write_text("".join(row for row in (ref / "nu_p_campbell.tsv").read_text().splitlines(True)
                                           if row.split() and row.split()[0]=="3"))
    # A deterministic set of empirical-format crossover positions for checking the original fixed-file route.
    with (work / "crossovers.txt").open("x") as out:
        for index in range(32):
            for parent in ("M","P"):
                for point in (26000000, 95000000, 161000000):
                    out.write(f"sample{index:02d} {parent} 3 {point+index*170003}\n")
    loci = 0
    with gzip.open(ref / "eur-matched.vcf.gz","rt") as source, gzip.open(work / "founders.vcf.gz","wt") as out:
        for row in source:
            if row.startswith("##"):
                out.write(row)
            elif row.startswith("#CHROM"):
                out.write("\t".join(row.rstrip("\n").split("\t")[:57])+"\n")
            else:
                fields = row.rstrip("\n").split("\t")
                if fields[0] == "3" and 108226 <= int(fields[1]) <= 197800244:
                    if loci % 40 == 0:
                        if fields[8] != "GT" or any(not re.fullmatch(r"[01]\|[01]",g) for g in fields[9:57]):
                            raise ValueError("Unexpected founder type or phase")
                        out.write("\t".join(fields[:57])+"\n")
                    loci += 1


def cases(ref, work):
    base = {"def":work/"human.def","map":ref/"refined_mf.simmap","seed":"3075670188","fam":True}
    small = {"def":work/"genotype.def","map":work/"chr3.map","seed":"3038461378","fam":True,"breakpoints":True}
    return {
        "poisson":{**base, "poisson":True},
        "interference":{**base, "interference":ref/"nu_p_campbell.tsv"},
        "fixed":{**small,"fixed-crossovers":work/"crossovers.txt"},
        "inbreeding":{**small,"def":work/"inbreeding.def","interference":work/"chr3.intf","seed":"1933301268"},
        "genotype":{**small,"interference":work/"chr3.intf","vcf":work/"founders.vcf.gz",
                    "error-rate":"0","missing-rate":"0","retain-phase":True,"founder-ids":True}}


DIRECT = {"def":"-d","map":"-m","seed":"--seed","fam":"--fam","breakpoints":"--bp","poisson":"--pois",
          "interference":"--intf","fixed-crossovers":"--fixed_co","vcf":"-i","error-rate":"--err_rate",
          "missing-rate":"--miss_rate","retain-phase":"--keep_phase","founder-ids":"--founder_ids"}


def arguments(case, original):
    args = []
    for name, value in case.items():
        args.append(DIRECT[name] if original else "--"+name)
        if value is not True:
            args.append(str(value))
    return args


def compare_files(left, right, name):
    if name.endswith(".gz"):
        with gzip.open(left,"rb") as a, gzip.open(right,"rb") as b:
            d1,d2=(hashlib.file_digest(f,"sha256").hexdigest() for f in (a,b))
    else:
        d1,d2=digest(left),digest(right)
    if d1 != d2:
        raise ValueError("Different outputs from original and packaged commands: " + name)
    return d1


def summarize(directory, inbreeding=False):
    rows = [line.split() for line in (directory / "simulation.seg").read_text().splitlines()]
    family = [row.split() for row in (directory/"simulation-everyone.fam").read_text().splitlines()]
    if inbreeding:
        types = collections.Counter(row[5] for row in rows)
        if types["HBD"] == 0 or any(row[0] != row[1] for row in rows if row[5] == "HBD"):
            raise ValueError("The inbred pedigree did not produce self-paired autozygous segments")
        return dict(segments=len(rows), states=dict(types), printed_samples=len(family), self_hbd=types["HBD"])
    offspring = {p[1]:p[2:4] for p in family if p[2]!="0" and p[3]!="0"}
    source = collections.Counter()
    classes = collections.Counter()
    lengths = collections.Counter()
    chromosomes = set()
    for a,b,chrom,start,end,state,gstart,gend,length in rows:
        if state not in ("IBD1","IBD2","HBD") or int(end)<int(start) or float(length)<0:
            raise ValueError("Invalid original segment")
        chromosomes.add(chrom)
        source[state] += 1
        if a in offspring.get(b,[]) or b in offspring.get(a,[]):
            if state != "IBD1":raise ValueError("Outbred parent/offspring state mismatch")
            classes["parent_offspring"] += 1
        elif a in offspring and b in offspring and offspring[a]==offspring[b]:
            classes[state] += 1
            lengths[state] += float(length)
        else:
            raise ValueError("Unexpected printed relationship in controlled nuclear family")
    if classes["parent_offspring"] != 2*len(offspring)*len(chromosomes):
        raise ValueError("Parent-offspring did not span each chromosome exactly once")
    return dict(segments=len(rows),states=dict(source),printed_samples=len(family),offspring=len(offspring),
                chromosomes=len(chromosomes),parent_offspring_segments=classes["parent_offspring"],
                sibling_segments={k:classes[k] for k in ("IBD1","IBD2")},
                sibling_total_cm={k:round(lengths[k],6) for k in ("IBD1","IBD2")})


def genotype_check(directory):
    family = [line.split() for line in (directory/"simulation-everyone.fam").read_text().splitlines()]
    children = [row[1:4] for row in family if row[2]!="0" and row[3]!="0"]
    variants,transmissions=0,0
    with gzip.open(directory/"simulation.vcf.gz","rt") as source:
        for line in source:
            if line.startswith("##"):continue
            fields=line.rstrip("\n").split("\t")
            if fields[0]=="#CHROM":
                samples=fields[9:]
                continue
            genotypes=dict(zip(samples,(x.split("|") for x in fields[9:]),strict=True))
            if any(len(pair)!=2 or "." in pair for pair in genotypes.values()):
                raise ValueError("Phased zero-error/missingness genotypes were expected")
            for child, father, mother in children:
                a,b=genotypes[child]
                if not ((a in genotypes[father] and b in genotypes[mother]) or
                        (b in genotypes[father] and a in genotypes[mother])):
                    raise ValueError("Mendelian inconsistency in original simulated calls")
                transmissions+=1
            variants+=1
    if variants < 1000 or len(samples)!=len(family) or not children:
        raise ValueError("Incomplete human-genotype qualification")
    return dict(founder_input_samples=48, output_samples=len(samples),variants=variants,
                simulated_children=len(children),mendelian_trios_by_locus=transmissions,violations=0)


def run(args):
    ref,work = args.references.resolve(),args.work.resolve()
    binaries={"1.4":args.v14.resolve(),"1.1.16":args.v1116.resolve()}
    if args.phase=="direct":
        work.mkdir()
        prepare(ref,work)
    else:
        if not args.jar or not args.jar_sha256 or digest(args.jar)!=args.jar_sha256:
            raise ValueError("Supply the verified candidate JAR and its SHA256")
    records=[]
    for release,binary in binaries.items():
        for name,case in cases(ref,work).items():
            direct=work/(release+"-"+name+"-direct")
            meta=work/(release+"-"+name+"-direct.json")
            if args.phase=="direct":
                direct.mkdir()
                cmd=[str(binary),*arguments(case,True),"-o","simulation"]
                with (direct/"screen.log").open("xb") as log:
                    subprocess.run(cmd,cwd=direct,stdout=log,stderr=subprocess.STDOUT,check=True)
                result=summarize(direct, inbreeding=name=="inbreeding")
                if name=="genotype":
                    result.update(genotype_check(direct))
                result.update(release=release,mode=name,seed=case["seed"],executable_sha256=digest(binary))
                meta.write_text(json.dumps(result,indent=2)+"\n")
            else:
                result=json.loads(meta.read_text())
                if result["executable_sha256"]!=digest(binary):raise ValueError("Direct binary changed")
                packaged=work/(release+"-"+name+"-packaged")
                cmd=[args.java,"-jar",str(args.jar.resolve()),"ped-sim","simulate-original","--ped-sim",str(binary),
                     "--release",release,*arguments(case,False),"--out",str(packaged)]
                subprocess.run(cmd,check=True)
                science=sorted(x.name for x in direct.glob("simulation*") if x.suffix!=".log")
                hashes={n:compare_files(direct/n,packaged/n,n) for n in science}
                result["exact_scientific_outputs"]=hashes
                summary=summarize(packaged, inbreeding=name=="inbreeding")
                result["original_segment_summary_verified"]=all(result[k]==v for k,v in summary.items())
                if not result["original_segment_summary_verified"]:raise ValueError("Summary differs")
                if name=="genotype" and any(result[k]!=v for k,v in genotype_check(packaged).items()):
                    raise ValueError("Mendelian comparison differs")
                records.append(result)
    if args.phase=="verify":
        result=dict(jar_sha256=args.jar_sha256,public_map_sha256=DIGESTS["refined_mf.simmap"],
                    three_p078_versions={"article":"1.4","notebook_banners":"1.1.16","supplement":"1.0.6"},
                    genotype_reference_sha256=PANEL_SHA,study_claim="Independent human simulations",
                    comparisons=records)
        with args.receipt.open("x") as out:json.dump(result,out,indent=2);out.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["direct","verify"])
    for key in ("references","work","v14","v1116"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--jar",type=Path)
    p.add_argument("--jar-sha256")
    p.add_argument("--receipt",type=Path)
    p.add_argument("--java",default="java")
    args=p.parse_args()
    if args.phase=="verify" and not args.receipt:p.error("verify requires --receipt")
    run(args)
