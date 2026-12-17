"""Recheck R007 against released Newick pairs, original R and direct Java 8 Sitka runs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

STUDY = {
    "B2-16_sitka_input.csv": "8ca5733f49890e6cc73ea4fba7d09e6fcaf89748eee1f85e57442cdcb59ab221",
    "B1-49_sitka_input.csv": "be02045841e67a5098b9ef09289c89ff60612aa569d2f1cfabf5cf1b53834b29",
    "B2-16-sitka.newick": "98195a576fa29c858b81ed448dba982231702266d74d4df4311be48c4a4a4609",
    "B2-18_sitka_input.csv": "478e4d04bf69223bb6b78f7c3d38467af0feb8e4dac95dcae77359a2e95cec0d",
    "B1-49-sitka.newick": "58139041692e3b342f2dedcd505e15a49e49178af5392c8cdc3d28cf0f442cdb",
    "B1-49-sitka-processed.newick": "b81abcd4a34c328789dc51023eb9044ace89d65b2d8ca5f4fea744000b0f6d92",
    "B2-16-sitka-processed.newick": "f27953ef82c283c72d29c610dfc7b44885f6d5b2410103111a44b3a91dd11440",
    "B2-18-sitka.newick": "d412cda3b34e65c91b20be661e884de184824a995f09bef60af563b10967d482",
    "B2-18-sitka-processed.newick": "8be1f461e11430a75e9bbc493434ccd5f1c2606fd7a9abbea51a9f45c84ca8b5"
}
REV = "14ef16cb4fb695ef22fc98482c654c5ce555e539"
R_SHA = "7cc63d8d35b80e20c9e7437d04e16203b49598f989200356b2960491f6708453"
IDS = ("B1-49","B2-16","B2-18")

def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def same_lines(a,b):
    return a.read_text(encoding="utf8").splitlines()==b.read_text(encoding="utf8").splitlines()

def run(cmd,cwd,expected=0):
    res=subprocess.run(cmd,cwd=cwd,capture_output=True,timeout=3600)
    if res.returncode!=expected:
        raise RuntimeError((res.returncode,(res.stdout+res.stderr)[-700:]))
    if expected:
        assert ("SKIP3" if expected==3 else "FAIL2") in res.stderr.decode(errors="replace")

def count_fixture(path):
    labels=["P"+str(i) for i in range(12)]
    rows=[]
    for chrom,starts in [("1",[0,1,2,4,5,6]),("2",[0,1,2,3,4]),("X",[0,1,2,3])]:
        for j in starts:
            locus=f"{chrom}_{j*500000+1}_{(j+1)*500000}"
            rows.append([locus]+[str((i*i+j*(i%4+1)+i//3)%5) for i in range(12)])
    with path.open("w",encoding="utf8",newline="") as out:
        writer=csv.writer(out)
        writer.writerow(labels)
        writer.writerows(rows[::-1])
    return labels

DIST = r"""
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(ape))
read_one <- function(path) {
    tree <- read.tree(path)
    stopifnot(all(tree$edge.length==1),!anyDuplicated(tree$tip.label))
    n <- length(tree$tip.label)
    children <- split(tree$edge[,2], tree$edge[,1])
    below <- function(i) {
        if(i<=n) return(tree$tip.label[i])
        return(sort(unlist(lapply(children[[as.character(i)]],below),use.names=FALSE)))
    }
    clades <- lapply(seq_len(tree$Nnode)+n,below)
    nontrivial <- unique(vapply(Filter(function(x) length(x)>1 && length(x)<n,clades),
                              function(x) paste(x,collapse="|"),""))
    markers <- setNames(vapply(clades,function(x) paste(x,collapse="|"),""),tree$node.label)
    list(tips=sort(tree$tip.label),clades=nontrivial,markers=markers[names(markers)!=""],
         distances=cophenetic.phylo(tree))
}
a <- read_one(args[1])
b <- read_one(args[2])
stopifnot(identical(a$tips,b$tips))
keys <- intersect(names(a$markers),names(b$markers))
delta <- a$distances[a$tips,a$tips]-b$distances[a$tips,a$tips]
d <- delta[lower.tri(delta)]
write.table(data.frame(cells=length(a$tips),published_clades=length(a$clades),fitted_clades=length(b$clades),
                       common_clades=length(intersect(a$clades,b$clades)),
                       published_markers=length(a$markers),fitted_markers=length(b$markers),
                       common_markers=length(keys),same_descendants=sum(a$markers[keys]==b$markers[keys]),
                       pairs=length(d),identical_distances=sum(d==0),max_abs_distance_delta=max(abs(d))),
            args[3],row.names=FALSE,quote=FALSE,sep="\t")
"""

def direct(args,base,source,tutorial=False):
    flags=["--experimentConfigs.managedExecutionFolder","false","--experimentConfigs.saveStandardStreams","false",
           "--experimentConfigs.resultsHTMLPage","false","--experimentConfigs.recordExecutionInfo","false"]
    def stage(name,main,params,output):
        target=base/name
        target.mkdir()
        run([args.java8,"-Dfile.encoding=UTF-8","-Djava.awt.headless=true","-Xmx1400m","-cp",
             str(args.lib/"*"),"corrupt."+main,*params,*flags],target)
        return target/output
    model=source
    options=[]
    if tutorial:
        corrected=stage("jitter","pre.StraightenJitter",["--input",source,"--neighborhoodSize","2"],"output.csv")
        model=stage("filter","pre.Filter",["--input",corrected,"--lowerFraction","0.05"],"filtered.csv")
        options=["--model.globalParameterization","true","--model.fprBound","0.1","--model.fnrBound","0.5",
                 "--engine","PT","--engine.initialization","FORWARD","--engine.nPassesPerScan","1",
                 "--engine.nScans","20","--engine.nChains","2"]
    samples=stage("fit","NoisyBinaryModel",["--model.binaryMatrix",model,"--engine.nThreads","Single",*options],
                  "samples/phylo.csv")
    average=stage("average","post.AverageCLMatrices",["--csvFile",samples,"--logisticTransform","false"],"average.csv")
    tree=stage("estimate","Greedy",["--tipInclusionProbabilities","ReadOnlyCLMatrix",average],"tree.newick")
    return samples,average,tree

def compare(args,folder):
    def packaged(name,op,src,options,expected=0):
        out=folder/name
        cmd=[args.java,"-jar",args.jar,"sitka",op,"--input",src,*options,
             "--out",out,"--no-config","--no-log"]
        run(cmd,folder,expected)
        if expected:
            assert not (out/"processed.newick").exists()
        return out
    def infer(name,src,tutorial=False):
        options=["--lib",args.lib,"--java",args.java8,"--profile","tutorial" if tutorial else "study"]
        if tutorial:
            options.extend(["--scans","20","--chains","2"])
        return packaged(name,"infer",src,options)
    def match(paths,dest,scans):
        for p,rel in zip(paths,("fit/samples/phylo.csv","average/average.csv","estimate/tree.newick")):
            if sha(p)!=sha(dest/rel):
                raise AssertionError("Direct and packaged results differ for "+rel)
        with paths[0].open(encoding="utf8",newline="") as stream:
            assert sum(1 for x in csv.DictReader(stream))==scans+1
    counts=folder/"raw.csv"
    count_fixture(counts)
    official=folder/"R.csv"
    converter=args.source/"sitkatree/example/cntob.R"
    assert sha(converter)==R_SHA
    run([args.rscript,"--vanilla",converter,"-i",counts,"-o",official],folder)
    full=folder/"counts.csv"
    full.write_text("bin,"+counts.read_text(),encoding="utf8")
    java=packaged("convert","convert",full,[])/"binary.csv"
    assert same_lines(official,java)
    n=len(java.read_text().splitlines())-1
    assert n==132
    packaged("absent","infer",java,["--java",args.java8,"--lib",folder/"missing","--profile","study"],3)
    bad=folder/"bad.csv"
    bad.write_bytes(java.read_bytes()+java.read_bytes().splitlines(keepends=True)[1])
    packaged("invalid","infer",bad,["--java",args.java8,"--lib",args.lib,"--profile","study"],2)
    short=folder/"direct"
    short.mkdir()
    t=direct(args,short,java,True)
    small=infer("tutorial",java,True)
    match(t,small,20)
    for key in ("jitter/output.csv","filter/filtered.csv"):
        assert sha(short/key)==sha(small/key)
    dist=folder/"compare.R"
    dist.write_text(DIST,encoding="utf8")
    cases={}
    for key in IDS:
        source=args.source/"study"/(key+"_sitka_input.csv")
        original=args.source/"study"/(key+"-sitka.newick")
        published=args.source/"study"/(key+"-sitka-processed.newick")
        proc=packaged(key+"process","process",source,["--tree",original])
        assert same_lines(published,proc/"processed.newick")
        if args.reference:
            paths=[args.reference/("d"+key+suffix) for suffix in
                   ("fit/samples/phylo.csv","avg/average.csv","tree/tree.newick")]
        else:
            ref=folder/(key+"direct")
            ref.mkdir()
            paths=direct(args,ref,source)
        if args.packaged:
            cache=json.loads((args.packaged/(key+".json")).read_text())
            assert cache["jar"]==sha(args.jar) and cache["input"]==sha(source) and cache["profile"]=="study"
            fitted=args.packaged/key
        else:
            fitted=infer(key,source)
        match(paths,fitted,1000)
        alternative=packaged(key+"directprocess","process",source,["--tree",paths[2]])
        assert same_lines(alternative/"processed.newick",fitted/"processed.newick")
        metrics=folder/(key+".tsv")
        run([args.rscript,"--vanilla",dist,published,fitted/"processed.newick",metrics],folder)
        with metrics.open("r",encoding="utf8") as stream:
            summary={k:int(v) for k,v in next(csv.DictReader(stream,delimiter="\t")).items()}
        summary.update(published_processing_exact=True,posterior_draws=1001,matched_upstream=True,
                       raw_tree_equal_to_publication=same_lines(original,paths[2]),
                       posterior_sha256=sha(paths[0]),average_sha256=sha(paths[1]),estimate_sha256=sha(paths[2]))
        cases[key]=summary
    return dict(study=cases,converter_values=n,missing_runtime_exit=3,duplicate_exit=2,tutorial_matched=True)

def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for this comparison")
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","source","out","rscript","java8","lib","reference","packaged"):
        parser.add_argument("--"+key,type=Path,required=key not in {"reference","packaged"})
    args=parser.parse_args()
    for k,v in vars(args).items():
        if v is not None:
            setattr(args,k,v.resolve())
    assert all(sha(args.source/"study"/name)==h for name,h in STUDY.items())
    with tempfile.TemporaryDirectory() as temp:
        report=compare(args,Path(temp))
    report.update(jar_sha256=sha(args.jar),upstream_revision=REV,converter_sha256=R_SHA,
                  runtime_sha256=sha(args.lib/"nowellpack.jar"),input_sha256=STUDY)
    with args.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")

if __name__=="__main__":
    main()
