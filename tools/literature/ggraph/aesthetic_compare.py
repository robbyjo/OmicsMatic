"""Compare the packaged graph aesthetic commands to the pinned, original R scale APIs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory


COLOURS = r'''
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(ggraph))
x <- read.delim(args[1], check.names=FALSE, na.strings=c("NA","\\N"))$value
limits <- if (args[3]=="trained") NULL else as.numeric(strsplit(args[3], ",", fixed=TRUE)[[1]])
s <- scale_edge_colour_gradient2(low=args[4],mid=args[5],high=args[6],midpoint=as.numeric(args[7]),limits=limits,na.value="white")
s$train(x)
writeLines(s$map(x), args[2])
'''

STYLE = r'''
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(dplyr))
edges <- read.delim(args[1],stringsAsFactors=FALSE)
results_df <- read.delim(args[2],stringsAsFactors=FALSE)
row.names(results_df) <- results_df$names
edge_df <- edges |> group_by(TF) |> top_n(3, wt=importance) |> ungroup()
nodes <- data.frame(vertex_names=unique(c(edge_df$TF,edge_df$target)))
v <- within(nodes,{
    source <- vertex_names %in% edge_df$TF
    pos <- results_df$names[results_df$pvals_adj<=.01 & results_df$logfoldchanges>.1]
    neg <- results_df$names[results_df$pvals_adj<=.01 & results_df$logfoldchanges<.1]
    fill <- ifelse(source,"darkred","grey80")
    fill[!source & vertex_names %in% pos] <- "steelblue1"
    fill[!source & vertex_names %in% neg] <- "darkgreen"
    size <- ifelse(source,6,1.5)
    colourTarget <- !source & fill %in% c("steelblue1","darkgreen")
    size[colourTarget] <- scales::rescale(abs(results_df[vertex_names[colourTarget],"logfoldchanges"]),to=c(2,4.5))
    font <- ifelse(source,2,4)
    label_size <- ifelse(source,1,.6)
    label <- ifelse(source | vertex_names %in% results_df$names[results_df$pvals_adj<=.01 & abs(results_df$logfoldchanges)>=.6],vertex_names,"")
})
out <- data.frame(name=v$vertex_names,fill=v$fill,size=v$size,label=v$label,font=v$font,label_size=v$label_size)
write.table(out,args[3],sep="\t",row.names=FALSE,quote=FALSE)
write.table(edge_df,args[4],sep="\t",row.names=FALSE,quote=FALSE)
'''


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compare(jar, rscript, java, output):
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(exist_ok=True, parents=True)
    rng = random.Random(41793)
    versions = subprocess.check_output([rscript,"--vanilla","-e",
        'cat(paste(vapply(c("ggraph","ggplot2","scales","farver"),function(p) as.character(packageVersion(p)),""), collapse=" "))'],
        text=True).strip().split()
    if versions != ["2.1.0","3.4.4","1.3.0","2.1.2"]:
        raise RuntimeError("Restore the reference ggraph runtime; observed versions "+str(versions))
    result = dict(jar_sha256=digest(jar), versions=dict(zip(["ggraph","ggplot2","scales","farver"],versions)),
                  colour_cases=[], status="PASS")
    with TemporaryDirectory(prefix=".ggraph-colours-",dir=output.parent) as area:
        work = Path(area)
        (work/"colours.R").write_text(COLOURS, encoding="utf-8")
        (work/"style.R").write_text(STYLE, encoding="utf-8")
        continuous = ["NA","NaN","-Inf","Inf",0,-3,1.5,-2.5,2.25]+[format(rng.uniform(-4,4),".17g") for _ in range(10000)]
        cases=[
            ("figure3","-3,1.5",0,["#004488","white","#994455"],continuous),
            ("figure4","-2.5,2.25",0,["#004488","white","#994455"],continuous),
            ("different-midpoint","-2.1,3.5",.9,["#01FC76","#442255","#EF75AC"],continuous),
            ("trained-dark","trained",-1,["#000000","#070707","#0D0C0E"],continuous),
            ("constant","trained",0,["black","white","black"],[2,2,"Inf","-Inf","NA"]),
            ("near-equal","1,1.000000000000001",.5,["black","white","black"],[1,1.0000000000000005,1.000000000000001,"NA"]),
        ]
        for tag, limits, midpoint, palette, values in cases:
            table, reference, out = work/(tag+".tsv"), work/(tag+"-original.txt"), work/(tag+"-java")
            write(table,[["value"],*[[x] for x in values]])
            subprocess.run([rscript,"--vanilla",work/"colours.R",table,reference,limits,*palette,str(midpoint)],check=True)
            cmd=[java,"-jar",jar,"ggraph","gradient","--table",table,"--column","value","--out",out,"--midpoint",
                 str(midpoint),"--low",palette[0],"--mid",palette[1],"--high",palette[2]]
            if limits!="trained":
                lo,hi = limits.split(","); cmd.extend(["--min",lo,"--max",hi])
            subprocess.run(cmd,check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            original=reference.read_text().splitlines()
            observed=[r["edge_colour"] for r in read(out/"colours.tsv")]
            if len(original)!=len(values) or observed!=original:
                examples=[(values[i],a,b) for i,(a,b) in enumerate(zip(original,observed)) if a!=b]
                raise ValueError(f"{tag} original/native colour discrepancies: {len(examples)}. First five: {examples[:5]}")
            result["colour_cases"].append(dict(name=tag,rows=len(values),matched=len(original)))
        edges=[["TF","target","importance"]]
        genes=[f"N{i}" for i in range(40)]
        for tf in ["R","S","T","U"]:
            for name in genes:
                edges.append([tf,name,rng.choice([1,2,3,4,5,5])])
        edges += [["S","R",5],["R","N5",5]]
        exp=[["names","logfoldchanges","pvals_adj"]]+[
            [name,rng.choice(["NA",-.6,-.005,.1,.599999,.6,1.2]),rng.choice([.01,.001,.008,.06])] for name in genes[:-2]]
        write(work/"edges.tsv",edges); write(work/"diff.tsv",exp)
        subprocess.run([rscript,"--vanilla",work/"style.R",work/"edges.tsv",work/"diff.tsv",work/"rn.tsv",work/"re.tsv"],check=True)
        dest=work/"native"; subprocess.run([java,"-jar",jar,"ggraph","style-regulatory","--top","3",
            "--interactions",work/"edges.tsv","--differential",work/"diff.tsv","--out",dest],check=True)
        rn,jn=read(work/"rn.tsv"),read(dest/"nodes.tsv")
        re,je=read(work/"re.tsv"),read(dest/"edges.tsv")
        assert len(rn)==len(jn) and len(re)==len(je)
        for a,b in zip(rn,jn):
            assert all(a[k]==b[k] for k in ["name","label","fill","font"])
            assert all(abs(float(a[k])-float(b[k]))<1e-12 for k in ["size","label_size"])
        assert [(x["TF"],x["target"],x["importance"]) for x in re]==[(x["from"],x["to"],x["weight"]) for x in je]
        result["regulatory_case"]=dict(edges=len(je),ordered_nodes=len(jn),all_categorical_aesthetics_equal=True,
                                       labels_equal=True,size_tolerance=1e-12,tied_top_n=3)
    with output.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2); f.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True);parser.add_argument("--rscript",required=True)
    parser.add_argument("--java",default="java");parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    compare(args.jar.resolve(),args.rscript,args.java,args.out.resolve())
