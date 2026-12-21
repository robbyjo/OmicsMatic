#!/usr/bin/env python3
"""Check the P244 published model and exercise its selection scripts on controlled data."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.request

HERE=Path(__file__).resolve().parent
PINS=HERE/"references.json"


def require(ok,message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def verify_sources(refs,files,fetch):
    for name,pin in files.items():
        path=refs/name
        if not path.exists() and fetch:
            with urllib.request.urlopen(pin["url"],timeout=120) as response:
                b=response.read()
            require(hashlib.sha256(b).hexdigest()==pin["sha256"],"Download changed: "+name)
            with path.open("xb") as dest:
                dest.write(b)
        require(sha(path)==pin["sha256"] and path.stat().st_size==pin["bytes"],
                "Restore the pinned reference: "+name)


def published(refs):
    import openpyxl
    import pypdf
    p=pypdf.PdfReader(next(refs.glob("NIHMS2111310-*.pdf"))).pages[4].extract_text()
    for term in ("309,191","137","clump-kb 250","clump-r2 0.2"):
        require(term in " ".join(p.split()),"Check the supplement for "+term)
    book=openpyxl.load_workbook(next(refs.glob("NIHMS2111310-*.xlsx")),read_only=True,data_only=True)
    try:
        table=[r[0] for r in book["Table S6"].iter_rows(min_row=3,values_only=True)]
    finally:
        book.close()
    model=[r.split()[0] for r in (refs/"latent.loadings.txt").read_text().splitlines()[1:]]
    require(len(table)==len(model)==len(set(table))==41259 and set(table)==set(model),
            "Table S6 and deposited rsIDs disagree")
    digest=hashlib.sha256("".join(x+"\n" for x in sorted(table)).encode()).hexdigest()
    require(digest=="4418bcd1cc2c103476fa42d493254dc4f9bb626251b8bc1f7f4705ccec4a56a7",
            "Unexpected rsID membership")
    return dict(published_candidates=309191,published_clumped=41260,model_rsids=len(model),
                table_s6_identical_membership=True,same_order=table==model,sorted_sha256=digest)


def text(path,s):
    with path.open("x",encoding="utf-8",newline="\n") as f:
        f.write(s)


def fixture(folder,traits):
    """Controlled genotypes, allele cases and repeated hits across the supplied roster."""
    n=80
    text(folder/"panel.fam","".join(f"F{i} S{i} 0 0 1 -9\n" for i in range(n)))
    # A distinct leader has the weaker minimum P. Also include a tied pair,
    # an exact 250 kb window boundary, and a two-way rsID mapping.
    base=[
        ("rs1",1,101,"A","G",2), ("rs2",1,102,"A","C",7),
        ("rs3",1,250102,"A","T",1), ("rs4",2,101,"C","G",3),
        ("rs5",2,102,"G","A",3), ("rs6",3,101,"A","C",5),
        ("rs7",3,101,"G","A",2), ("rs8",4,101,"A","C",1),
        ("rs9",4,103,"C","G",2), ("rs10",5,103,"G","A",1),
        ("rs11",6,28477796,"A","C",1), ("rs12",6,28477797,"A","T",1),
        ("rs13",6,33448353,"C","G",1), ("rs14",6,33448354,"A","C",1),
        ("rs15",7,100,"T","A",1), ("rs16",7,101,"A","C",1),
        ("rs17",7,102,"A","C",1), ("rs18",7,103,"A","G",1),
        ("rs19",7,104,"A","G",1), ("rs20",7,105,"A","G",1),
        ("rs21",7,106,"A","G",1), ("rs22",8,100,"A","T",len(traits)),
        ("rs23",8,100,"A","G",0), ("rs24",8,101,"A","G",1)]
    bim=[]
    bed=bytearray(b"\x6c\x1b\x01")
    qc=["chrom\tpos\tref\talt\trsid\tvarid\thigh_quality\tnearest_genes\tinfo\tac_EUR\taf_EUR\tgnomad_genomes_an_EUR\tgnomad_genomes_af_EUR"]
    hm=["ID"]
    ids=[]
    prev=None
    for k,(rs,c,pos,a,b,hits) in enumerate(base,1):
        loc=f"{c}:{pos}"
        if prev!=loc:
            bim.append(f"{c} {loc} 0 {pos} {a} {b}")
            bed.extend(bytes([0x38,0xfc,0x03,0xbb,0xc0])*(n//20))
        prev=loc
        hq="false" if k==15 else "true"
        info=".90" if k==16 else ".97"
        af=".01" if k==17 else ".08"
        alt="TG" if k==18 else b
        qc.append(f"{c}\t{pos}\t{a}\t{alt}\t{rs}\t{loc}\t{hq}\tX\t{info}\t100\t{af}\t900\t.1")
        if k==19:
            qc.append("7\t200\tA\tG\trs19\t7:200\ttrue\tX\t.5\t100\t.2\t900\t.1")
        if k!=8:
            hm.append(rs)
        if k!=9:
            ids.append(f"{loc}:{b}:{a}" if k==2 else f"{loc}:{a}:{b}")
    text(folder/"panel.bim","\n".join(bim)+"\n")
    (folder/"panel.bed").write_bytes(bed)
    for name,lines in (("qc.tsv",qc),("hm.tsv",hm),("reference.txt",ids)):
        text(folder/name,"\n".join(lines)+"\n")
    roster=["trait\tfile"]
    files=[]
    for i,trait in enumerate(traits):
        name=f"g{i:04d}.tsv"
        roster.append(f"{trait}\t{name}")
        files.append(name)
        lines=["SNP\tA1\tA2\tP\tFRQ"]
        for k,(rs,c,pos,a,b,hits) in enumerate(base,1):
            p="1e-30" if k==1 else ("1e-5" if k==20 else "1e-6")
            freq={21:".009",24:".01",10:".998"}.get(k,".2")
            if i<hits:
                lines.append(f"{rs}\t{a}\t{b}\t{p}\t{freq}")
        text(folder/name,"\n".join(lines)+"\n")
    text(folder/"studies.tsv","\n".join(roster)+"\n")
    text(folder/"files.txt","\n".join(files)+"\n")



def rows(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def parse(s):
    return [line.split() for line in s.splitlines() if line.strip()]


def check(opts,pins,folder):
    refs=opts.references.resolve()
    history=pins["historical"]
    def invoke(*cmd):
        p=subprocess.run(cmd,cwd=folder,capture_output=True,text=True,timeout=300)
        if p.stderr:
            print(p.stderr.strip(),file=sys.stderr)
        if p.returncode:
            print(p.stdout[-600:],file=sys.stderr)
            if p.returncode==3:
                raise SystemExit(3)
            raise ValueError("Execution failed: "+str(cmd[0]))
        return p.stdout

    traits=[r.split()[1] for r in (refs/"traits.txt").read_text().splitlines()]
    require(len(set(traits))==len(traits)==137,"Check trait roster")
    fixture(folder,traits)
    invoke(sys.executable,refs/"unionVariants.py","--gwas_list","files.txt","--gwas_dir",".",
           "--output","union.txt","--type","ldsc_custom","--pval","1e-5","--output_counts","counts.txt")
    def author(src,out):
        invoke(opts.rscript,"--vanilla",HERE/"verify.R",refs,src,out)
        return parse((folder/out).read_text())
    score=author("counts.txt","scores.txt")
    counts=dict(parse((folder/"counts.txt").read_text()))
    require(score[0]==["SNP","P"] and len(score)==11,"Unexpected R marker selection")
    for name in ("panel.bed","panel.bim","panel.fam","scores.txt","historical.py"):
        f=(HERE if name=="historical.py" else folder)/name
        b=f.read_bytes()
        if name=="scores.txt":
            b=f.read_text().replace("\n","\r\n").encode()
        if name=="historical.py":
            b=b.replace(b"\r\n",b"\n")
        require(hashlib.sha256(b).hexdigest()==history["inputs"][name],"Historical control changed: "+name)
    expected=parse(history["report"]["report"])
    leads=[row[2] for row in expected[1:]]
    require(len(leads)==7 and leads==history["report"]["leads"],"Check historical report")
    text(folder/"leads.txt","SNP\n"+"\n".join(leads)+"\n")
    mapping=author("leads.txt","mapped.txt")
    cmd=[opts.java,"-jar",opts.jar.resolve(),"plink-clump","--bfile","panel",
         "--gleanr-studies","studies.tsv","--variant-qc","qc.tsv","--hapmap3","hm.tsv",
         "--reference-ids","reference.txt"]
    native=folder/"native"
    invoke(*cmd,"--out",native)
    audit=rows(native/"candidates.tsv")
    require({r["rsid"]:float(r["priority"]) for r in audit}=={k:float(v) for k,v in counts.items()},
            "Java differs from unionVariants.py")
    selected=rows(native/"priority.tsv")
    require([r["SNP"] for r in selected]==[r[0] for r in score[1:]],"Java differs from pre-pruning R")
    error=max(abs(float(a["P"])-float(b[1])) for a,b in zip(selected,score[1:]))
    require(error<1e-14,"Unexpected score difference")
    actual=parse((native/"clumped.tsv").read_text())
    require(actual[0]==expected[0] and len(actual)==len(expected),"Unexpected Java report shape")
    for row,control in zip(actual[1:],expected[1:]):
        # PLINK prints three significant digits in P. Compare every other field exactly.
        require(row[:4]+row[5:]==control[:4]+control[5:] and
                float(format(float(row[4]),".3g"))==float(control[4]),"Historical mismatch: "+str(row))
    mapped=rows(native/"mapped-rsids.tsv")
    require(sorted([[r["SNP"],r["rsid"]] for r in mapped])==sorted(mapping) and
            [r["rsid"] for r in mapped if r["nominated_lead"]=="false"]==["rs23"],
            "Check post-clump mapping ambiguity")
    require([r["SNP"] for r in rows(native/"leads.tsv")]==leads,"Nominated leads disagree")
    comparisons=[]
    for num,exe in enumerate(opts.plink):
        digest=sha(exe)
        build=next((b for b in pins["builds"] if b["exe_sha256"]==digest),None)
        require(build,"Use a PLINK executable from references.json")
        dest=folder/f"comparison{num}"
        invoke(*cmd,"--compare-plink",exe.resolve(),"--out",dest)
        require(actual==parse((dest/"clumped.tsv").read_text()),"Java results changed during comparison")
        upstream=parse((dest/"upstream.clumped").read_text())
        other=[r[2] for r in upstream[1:]]
        diff=rows(dest/"differences.tsv")
        old=build["version"].startswith("PLINK v1.90b6.")
        require(other==(["8:100","1:102","2:102","6:28477796","6:33448354","5:103","1:250102"]
                        if old else leads) and len(diff)==(15 if old else 0),
                "Unexpected difference from "+build["version"])
        comparisons.append(dict(version=build["version"],leads=other,differences=diff))
    if not comparisons:
        print("SKIPPED optional live PLINK comparisons. Supply --plink for each pinned build.",file=sys.stderr)
    return dict(traits=len(traits),qualifying_ids=len(counts),eligible=len(selected),max_score_error=error,
                historical_control=history["report"]["version"],leads=leads,position_mappings=len(mapped),
                live_comparisons=comparisons)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--references",type=Path,required=True)
    ap.add_argument("--fetch",action="store_true")
    ap.add_argument("--fixture-dir",type=Path,help="Retain synthetic data in a new directory")
    ap.add_argument("--jar",type=Path,required=True)
    ap.add_argument("--java",default="java")
    ap.add_argument("--rscript",default="Rscript")
    ap.add_argument("--plink",type=Path,action="append",default=[])
    ap.add_argument("--out",type=Path,required=True)
    opts=ap.parse_args()
    pins=json.loads(PINS.read_text(encoding="utf-8"))
    if opts.fetch:
        opts.references.mkdir(exist_ok=True,parents=True)
    verify_sources(opts.references,pins["files"],opts.fetch)
    model=published(opts.references)
    with tempfile.TemporaryDirectory() as d:
        folder=Path(d)
        if opts.fixture_dir:
            folder=opts.fixture_dir.resolve()
            folder.mkdir()
        sim=check(opts,pins,folder)
    result=dict(status="PASS",jar_sha256=sha(opts.jar),references=sha(PINS),
                cases=dict(model=model,simulation=sim))
    text(opts.out,json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    try:
        main()
    except (ModuleNotFoundError,FileNotFoundError) as e:
        print(f"SKIP3. Check dependencies and restore the pinned files. {e}",file=sys.stderr)
        sys.exit(3)
    except (ValueError,OSError,subprocess.TimeoutExpired) as e:
        print(f"FAIL2. Check inputs and source comparison. {e}",file=sys.stderr)
        sys.exit(2)
