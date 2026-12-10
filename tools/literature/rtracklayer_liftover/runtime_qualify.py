#!/usr/bin/env python3
"""Compare the packaged ranges-original command with both authentic rtracklayer editions."""
import argparse, concurrent.futures, csv, gzip, hashlib, json, os, subprocess, tarfile
from pathlib import Path

HEAD = ["id","chrom","start","end","strand","note","origin"]
CHAIN = """chain 30 chrA 100 + 10 35 chr1 200 + 60 86 1
10 3 4
12

chain 4 chrA 100 + 12 22 chr2 200 - 30 40 2
10

chain 10 chrB 100 - 10 30 chr3 200 + 40 60 3
20

chain 2 chrBoth 100 - 20 30 chr4 200 - 50 60 4
10

chain 1 chr_alt 100 + 0 15 chr5 100 + 10 25 5
15

chain 4 chrC 100 + 0 10 chrT_alt 100 + 20 30 6
10

chain 4 chr.dot 100 + 0 10 chr.D 100 + 40 50 7
10

"""
BASE = [
    ["dup","chrA",11,35,"+","NA","spanning"],
    ["dup","chrA",14,15,"-","","repeat"],
    ["","chrA",21,23,"*","é","gap mixture"],
    ["end","chrA",35,35,"*","last","closed"],
    ["beyond","chrA",36,37,"+","none","outside"],
    ["zero","chrA",16,15,"-","zero-width","inside"],
    ["zero-boundary","chrA",11,10,"+","","start"],
    ["rev","chrB",71,90,"+","source reversed","range"],
    ["both","chrBoth",72,76,"-","both reversed","range"],
    ["under","chr_alt",1,10,"*","source '_'","component"],
    ["under","chrC",1,10,"+","destination '_'","component"],
    ["dot","chr.dot",1,10,"+","literal period","component"],
    ["no","not-in-chain",3,5,"-","unmapped","missing"]]

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def write(p, rows):
    with p.open("w", newline="", encoding="utf-8") as sink:
        csv.writer(sink, delimiter="\t", lineterminator="\n").writerows(rows)

def read(p):
    with p.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def run(cmd, env, log, expected=0):
    with log.open("wb") as f:
        res = subprocess.run(list(map(str,cmd)), env=env, stdout=f, stderr=subprocess.STDOUT)
    check(res.returncode==expected, f"{log}: expected {expected}, observed {res.returncode}: " +
          log.read_text(errors="replace")[-800:])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","references","out","old-r","new-r","old-library","new-library"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--workers",type=int,default=2)
    args=p.parse_args()
    refs=args.references.resolve()
    out=args.out.resolve()
    out.mkdir(exist_ok=False)
    ch=out/"edge.chain"
    ch.write_text(CHAIN)
    (out/"compressed").write_bytes(gzip.compress(ch.read_bytes(),mtime=0))
    hg=out/"human.chain"
    hg.write_bytes(gzip.decompress((refs/"hg19ToHg38.over.chain.gz").read_bytes()))
    with tarfile.open(refs/"rtracklayer_1.62.0.tar.gz") as tar:
        gene=tar.extractfile("rtracklayer/inst/tests/genes.gff3").read()
    human=[]
    for line in gene.decode().splitlines():
        if line == "##FASTA" or line.startswith(">"):
            break
        if line and not line.startswith("#"):
            chrom,_,ft,start,end,score,strand,_,annotation=line.split("\t")
            human.append([ft,chrom,start,end,"*" if strand in {".","?"} else strand,annotation,score])
    cases={"edge-default":(BASE,ch,"_",False),"edge-all-gzip":(BASE,ch,"none",True),
           "literal-period":(BASE,ch,".",False),"query-heavy-order":(BASE*7,ch,"none",False),
           "header-only":([],ch,"_",False),"all-unmapped":([BASE[-1]],ch,"_",False),
           "zero-width":([BASE[5],BASE[6]],ch,"none",False),
           "human-gff3-hg19-hg38":(human,hg,"_",False)}
    for case,(rows,_,_,_) in cases.items():
        write(out/(case+".tsv"),[HEAD,*rows])
    oracle=Path(__file__).with_name("runtime_reference.R").resolve()
    editions={"1.62.0":(args.old_r,args.old_library),"1.72.0":(args.new_r,args.new_library)}
    java=["java","-Xmx384m","-jar",args.jar.resolve(),"liftover-r","ranges-original"]
    def good(key):
        v,c=key
        r,lib=editions[v]; env={**os.environ,"R_LIBS_USER":str(lib.resolve())}
        rows,chain,exclude,zipped=cases[c]
        target=out/(v+"-"+c); target.mkdir()
        direct=target/"direct"; direct.mkdir()
        inp=out/(c+".tsv")
        run([r,"--vanilla",oracle,inp,chain,exclude,direct],env,target/"direct.log")
        product=target/"packaged"
        flag=[] if exclude=="_" else ["--exclude",exclude]
        run(java+["--input",inp,"--chain",out/"compressed" if zipped else chain,
                 "--edition",v,"--rscript",r,"--r-library",lib,"--out",product]+flag,
            env,target/"packaged.log")
        for f in ("ranges.tsv","counts.tsv"):
            check((direct/f).read_bytes()==(product/f).read_bytes(),f"{v}/{c}: differing {f}")
        counts=read(product/"counts.tsv"); hits=read(product/"ranges.tsv")
        check(len(counts)==len(rows) and len(hits)==sum(int(x["mappings"]) for x in counts),c+" counts")
        if c.startswith("edge-"):
            check(any(x["id"]=="dup" and int(x["hit"])>1 for x in hits),c)
            check(any(x["id"]=="zero" and int(x["end"])+1==int(x["start"]) for x in hits),c)
            check(any(x["id"]=="rev" and x["strand"]=="-" for x in hits),c)
            check(any(x["id"]=="both" and x["strand"]=="-" for x in hits),c)
            check((sum(x["id"]=="under" for x in hits)==2)==zipped,c+" exclude")
        if c=="literal-period":
            check(all(x["id"]!="dot" for x in hits) and any(x["id"]=="under" for x in hits),c)
        if c.startswith("human"):
            check(len(rows)>20 and len(hits)>20 and any("TUBB8" in x["note"] for x in hits),c)
        return (v,c),dict(input_rows=len(rows),mapped_blocks=len(hits),zero_hit_rows=sum(x["mappings"]=="0" for x in counts),
                          multi_hit_rows=sum(int(x["mappings"])>1 for x in counts),both_tables_byte_identical=True,
                          ranges_sha256=digest(product/"ranges.tsv"),counts_sha256=digest(product/"counts.tsv"))
    results={v:{} for v in editions}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        for (v,c),case in pool.map(good,[(v,c) for v in editions for c in cases]):
            results[v][c]=case
    incomplete=out/"no-final-separator.chain"; incomplete.write_text(CHAIN.rstrip()+"\n")
    bad=out/"bad.tsv"; write(bad,[HEAD,["id","chrA",17,15,"+","x","bad"]])
    collision=out/"header.tsv";write(collision,[HEAD+["hit"],BASE[0]+["X"]])
    negative={}
    def failed(name,inp,chain,r,version,code,text):
        folder=out/("negative-"+name)
        run(java+["--edition",version,"--input",inp,"--chain",chain,"--rscript",r,"--out",folder],
            os.environ,out/(name+".log"),code)
        warning=(folder/"WARNINGS.md").read_text()
        check(text in warning and not (folder/"ranges.tsv").exists() and not (folder/"counts.tsv").exists(),name)
        negative[name]=dict(exit_code=code,warning_contains=text,withheld_result_tables=True)
    inp=out/"edge-default.tsv"
    failed("missing-r",inp,ch,out/"no-R","1.62.0",3,"Could not start Rscript")
    failed("wrong-engine",inp,ch,args.new_r,"1.62.0",3,"but loaded 1.72.0")
    failed("invalid-coordinate",bad,ch,args.old_r,"1.62.0",2,"end >= start - 1")
    failed("reserved-header",collision,ch,args.old_r,"1.62.0",2,"reserved")
    failed("chain-final-separator",inp,incomplete,args.old_r,"1.62.0",2,"incomplete block")
    direct_error=out/"genuine-original-incomplete.log"
    run([args.old_r,"--vanilla",oracle,inp,incomplete,"_",out],os.environ,direct_error,1)
    check("incomplete block" in direct_error.read_text(),"Genuine reference error")
    summary=dict(status="PASS",jar_sha256=digest(args.jar),reference_script_sha256=digest(oracle),
                 qualifier_sha256=digest(Path(__file__)),editions=results,negative=negative,
                 genuine_original_incomplete_block=True,
                 human_fixture=dict(source_member="rtracklayer/inst/tests/genes.gff3",bytes=len(gene),
                                    sha256=hashlib.sha256(gene).hexdigest(),chain_sha256=digest(refs/"hg19ToHg38.over.chain.gz")))
    (out/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(summary,indent=2)+"\n")

if __name__=="__main__":
    main()
