"""Check the tagged C++ 64-bit transpose using 36 measured public donors and pair-complete panels <=32."""
import collections
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import subprocess
import sys
import urllib.request
from original_install import sha

def main(work, vcf):
    out=work/"large"
    out.mkdir(exist_ok=True)
    if not vcf.exists():
        urllib.request.urlretrieve("https://ndownloader.figshare.com/files/49921710",vcf)
    assert sha(vcf)=="56b40e62c3d35e1eeba3943d70a8bd06839263f757f725165cbd256efbcd051b"
    executable=Path.home()/".local/opt/omicsmatic/ibis/1.20.9/bin/ibis"
    prefix=out/"raw"
    def run(args,log):
        with log.open("w") as stream:
            subprocess.run(list(map(str,args)),stdout=stream,stderr=subprocess.STDOUT,check=True)
    run(["plink2","--vcf",vcf,"--chr","22","--snps-only","just-acgt","--max-alleles","2","--make-bed","--out",prefix],out/"create.log")
    with (out/"cohort.bim").open("w") as dest,(out/"map.log").open("w") as log:
        subprocess.run(["perl",str(executable.parent/"add-map-plink.pl"),"--cm",str(prefix)+".bim",str(work/"observed/map22.tsv")],stdout=dest,stderr=log,check=True)
    for ext in ("bed","fam"):
        shutil.copyfile(out/f"raw.{ext}",out/f"cohort.{ext}")
    fam=[line.split()[:2] for line in (out/"cohort.fam").read_text().splitlines()]
    n=len(fam)
    assert n==36
    ids={row[1]:i for i,row in enumerate(fam)}
    def detect(label,p):
        folder=out/label
        folder.mkdir(exist_ok=True)
        run([executable,"-b",p,"-o",folder/"ibis","-2","-hbd","-printCoef","-noFamID"],folder/"run.log")
        return [line.split("\t") for line in (folder/"ibis.seg").read_text().splitlines()]
    full=detect("full",out/"cohort")
    rows=[]
    covered=set()
    groups=[list(range(start,min(start+16,n))) for start in range(0,n,16)]
    for a,b in itertools.combinations_with_replacement(range(len(groups)),2):
        include=sorted(set(groups[a]+groups[b]))
        if a==b:
            eligible=set(itertools.combinations(include,2))
        else:
            eligible=set(itertools.product(groups[a],groups[b]))
        assert not eligible.intersection(covered)
        covered.update(eligible)
        tile=out/f"tile{a}-{b}"
        tile.mkdir(exist_ok=True)
        keep=tile/"keep.txt"
        keep.write_text("".join("\t".join(fam[i])+"\n" for i in include))
        run(["plink2","--bfile",out/"cohort","--keep",keep,"--make-bed","--out",tile/"panel"],tile/"prepare.log")
        found=detect(tile.name,tile/"panel")
        rows.extend(r for r in found if tuple(sorted((ids[r[0]],ids[r[1]]))) in eligible)
    assert len(covered)==n*(n-1)//2
    def key(r):
        return tuple(sorted((ids[r[0]],ids[r[1]]))),tuple(r[2:])
    fullset=collections.Counter(map(key,full)); tileset=collections.Counter(map(key,rows))
    discrepancies=sorted(set(pair for pair,rec in (fullset-tileset))|set(pair for pair,rec in (tileset-fullset)))
    assert discrepancies and all(max(p)>=32 for p in discrepancies)
    def types(a): return dict(collections.Counter(r[5] for r in a))
    bottom=set(itertools.combinations(range(32,36),2))
    def subset(a): return [r for r in a if tuple(sorted((ids[r[0]],ids[r[1]]))) in bottom and r[5]=="IBD2"]
    whole=subset(full); safe=subset(rows)
    (out/"verified-tiled.seg").write_text("".join("\t".join(r)+"\n" for r in rows))
    report={"status":"PASS","source":"https://ndownloader.figshare.com/files/49921710","source_sha256":sha(vcf),
            "assembly":"hs37d5","chromosome":"22","samples":n,"bim_markers":len((out/"cohort.bim").read_text().splitlines()),
            "total_pairs":len(covered),"small_panel_sizes":[16,32,20,16,20,4],"full_source_calls":types(full),"complete_tiled_calls":types(rows),
            "discordant_pairs":len(discrepancies),"discordant_pairs_among_first_32":sum(max(p)<32 for p in discrepancies),
            "last_four_pairs":len(bottom),"last_four_full_panel_IBD2":len(whole),"last_four_tiled_IBD2":len(safe),
            "last_four_full_IBD2_lengths_cM":[min(float(r[8]) for r in whole),max(float(r[8]) for r in whole)] if whole else [],
            "source_expression":"IBIS.cc lines 709-714 use 64-127 as a uint64_t shift count for samples 33-64 of each 64-person block. This has undefined C++ behavior; resulting segment discrepancies can be compiler dependent."}
    (work/"ORIGINAL-LARGE-PANEL.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":
    main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
