/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** The R bridge handles Bioconductor objects, annotation queries and original plotting. */
final class AtlasCellsR {
    private AtlasCellsR() {}

    private static final String SCRIPT = """
            args <- commandArgs(TRUE)
            op <- args[1]
            input <- args[2]
            root <- args[3]
            packages <- switch(op,
                symbols=c("AnnotationDbi","org.Hs.eg.db"),
                volcano=c("EnhancedVolcano","ggplot2","ggrepel"),
                c("SingleCellExperiment","SummarizedExperiment","S4Vectors"))
            missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
            if(length(missing)) {
                message("Missing or unloadable Bioconductor dependencies: ",paste(missing,collapse=", "))
                quit(status=3)
            }
            emit <- function(x, name) {
                for(v in c(list(names(x)),x)) {
                    if(anyNA(v) || any(grepl('[\\\\r\\\\n\\\\t"]',as.character(v),perl=TRUE))) stop("Missing or unsafe TSV value in ",name)
                }
                write.table(x,name,sep="\\t",row.names=FALSE,quote=FALSE,fileEncoding="UTF-8")
            }
            options(digits=17,scipen=99)
            emit(data.frame(package=packages,version=vapply(packages,function(p) as.character(packageVersion(p)),"")), "versions.tsv")
            if(op %in% c("summarize","trajectory")) {
                obj <- readRDS(input)
                if(!methods::is(obj,"SingleCellExperiment")) stop("Expected a SingleCellExperiment")
                ids <- colnames(obj)
                if(is.null(ids) || anyDuplicated(ids)) stop("Provide unique SCE column names")
                meta <- SummarizedExperiment::colData(obj)
                fields <- if(op=="summarize") c("celltype_level2","AreaShape_Area") else c("study","organ_unified","disease")
                if(!all(fields %in% colnames(meta))) stop("Missing SCE metadata. Need ",paste(fields,collapse=", "))
                emit(data.frame(cell=ids,as.data.frame(meta[,fields,drop=FALSE])),file.path(root,"cells.tsv"))
                if(op=="summarize") {
                    if(is.null(rownames(obj))) stop("Expected SCE marker names")
                    mc <- SummarizedExperiment::rowData(obj)$marker_class
                    if(is.null(mc)) stop("Missing marker_class")
                    marker <- rownames(obj)
                    emit(data.frame(marker=marker,marker_class=mc),file.path(root,"markers.tsv"))
                    mat <- SummarizedExperiment::assay(obj,"exprs")
                    dest <- file.path(root,"exprs.tsv")
                    for(begin in seq.int(1,ncol(obj),by=2048)) {
                        ix <- begin:min(ncol(obj),begin+2047)
                        block <- data.frame(cell=ids[ix],t(as.matrix(mat[,ix,drop=FALSE])),check.names=FALSE)
                        names(block) <- c("cell",marker)
                        write.table(block,dest,append=begin>1,sep="\\t",quote=FALSE,row.names=FALSE,
                                    col.names=begin==1,fileEncoding="UTF-8")
                    }
                    edges <- SingleCellExperiment::colPair(obj,"neighborhood")
                    emit(data.frame(from=ids[S4Vectors::from(edges)],to=ids[S4Vectors::to(edges)]),file.path(root,"hits.tsv"))
                }
            } else if(op=="symbols") {
                keys <- readLines(input,encoding="UTF-8",warn=FALSE)
                tab <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,keys=keys,columns="SYMBOL",keytype="ENSEMBL")
                tab$SYMBOL[is.na(tab$SYMBOL)] <- "Unknown"
                emit(tab[,c("ENSEMBL","SYMBOL")],"mapping.tsv")
            } else {
                df <- read.delim(input,check.names=FALSE,colClasses=c("integer","character","character","numeric","numeric","character","character"),
                                 quote="\\\"",na.strings=character(),fileEncoding="UTF-8")
                set.seed(22)
                grDevices::pdf("volcano.pdf",width=5,height=7,onefile=TRUE)
                for(i in unique(df$panel)) {
                    f <- df[df$panel==i,,drop=FALSE]
                    rownames(f) <- f$celltype
                    colors <- setNames(f$colour,f$category)
                    plot <- EnhancedVolcano::EnhancedVolcano(f,lab=f$celltype,title=f$Location[1],
                        x="L2Fchange",y="p",xlab="log2 fold change",ylab="-log10(P)",pCutoff=0.05,FCcutoff=0,drawConnectors=TRUE,
                        colAlpha=0.6,ylim=c(0,5.5),pointSize=3,labSize=3,gridlines.minor=FALSE,
                        gridlines.major=FALSE,cutoffLineType="dashed",cutoffLineCol="#d3d3d3",
                        border="full",borderColour="black",borderWidth=0.5,colCustom=colors)
                    print(plot)
                }
                grDevices::dev.off()
                writeLines(as.character(length(unique(df$panel))),"panels.txt")
            }
            """;

    static void run(String op,Map<String,String> options,Path dir,Path scratch,Path source,
                    Map<String,Object> manifest,List<String> warnings) throws Exception {
        if (!options.containsKey("rscript")) throw new VariantScoreAnalysis.Unavailable("Supply --rscript EXE with the required Bioconductor packages");
        Pin r = input(options,"rscript");
        Path script = Files.writeString(scratch.resolve("atlas.R"),SCRIPT);
        Path log = dir.resolve("engine.log");
        int code = process(List.of(r.path().toString(),"--vanilla",script.toAbsolutePath().toString(),op,
                source.toAbsolutePath().toString(),scratch.toAbsolutePath().toString()),log,dir,
                positive(options.getOrDefault("timeout","1800"),"timeout"));
        r.check();
        manifest.put("rscript_sha256",r.sha256());
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install the listed R packages with BiocManager. " + diagnostic(log));
        if (code!=0 || !Files.isRegularFile(dir.resolve("versions.tsv")))
            throw new IOException("R failed for " + op + ". Check object class, data and packages. " + diagnostic(log));
        try (var lines = Files.lines(log,java.nio.charset.StandardCharsets.ISO_8859_1)) {
            if (lines.anyMatch(s -> s.toLowerCase(Locale.ROOT).contains("warning")))
                warnings.add("WARNING. R reported warnings. Inspect engine.log and versions.tsv before using the results.");
        }
    }

    static void symbols(Path dge,Path mapping,Map<String,String> opts,Path dir,Path scratch,
                        Map<String,Object> m,List<String> warnings) throws Exception {
        var genes = new LinkedHashSet<String>();
        boolean ensembl = false;
        try (var t = open(dge,"gene")) {
            if (t.getHeaderNames().contains("ensembl")) throw new IOException("Reserve the ensembl column for the original IDs");
            for (var row : t) {
                String gene = field(row,"gene");
                if (gene.contains("\n") || gene.contains("\r") || gene.contains("\t"))
                    throw new IOException("Invalid gene identifier");
                ensembl |= gene.contains("ENS");
                genes.add(gene);
            }
        }
        if (!ensembl) throw new IOException("The R046 symbol lookup requires Ensembl identifiers");
        if (mapping==null) {
            run("symbols",opts,dir,scratch,Files.write(scratch.resolve("keys.txt"),genes),m,warnings);
            mapping = dir.resolve("mapping.tsv");
            if (!Files.isRegularFile(mapping)) throw new IOException("R returned no mapping");
        }
        var first = new HashMap<String,String>();
        var ambiguous = new HashSet<String>();
        try (var t = open(mapping,"ENSEMBL","SYMBOL")) {
            for (var row : t) {
                String id = field(row,"ENSEMBL"), symbol = field(row,"SYMBOL");
                if (!genes.contains(id)) continue;
                if (symbol.equals("NA")) symbol = "Unknown";
                String prev = first.putIfAbsent(id,symbol);
                if (prev!=null && !prev.equals(symbol)) ambiguous.add(id);
            }
        }
        if (first.isEmpty()) throw new IOException("No matching keys. Verify identifiers and annotation release");
        int missing = 0, rows = 0;
        try (var t = open(dge,"gene")) {
            var names = new ArrayList<>(t.getHeaderNames());
            int index = names.indexOf("gene");
            names.add("ensembl");
            try (var tab = output(dir,"annotated.tsv",names.toArray(String[]::new))) {
                for (var row : t) {
                    String id = field(row,"gene");
                    String symbol = first.getOrDefault(id,"Unknown");
                    if (symbol.equals("Unknown")) missing++;
                    var values = new ArrayList<>(row.toList());
                    values.add(id);
                    values.set(index,symbol);
                    tab.printRecord(values.toArray());
                    rows++;
                }
            }
        }
        if (!ambiguous.isEmpty()) warnings.add("WARNING. Multiple symbols for " + ambiguous.size()
                + " IDs. Used the first match in returned order as in R046. Review the mapping.");
        if (missing>0) warnings.add("WARNING. Marked " + missing + " rows as Unknown. Check exact IDs and database version.");
        m.put("dge_rows",rows);
        m.put("unmapped_rows",missing);
        m.put("ambiguous_keys",ambiguous.size());
    }

    static void volcano(Path counts,Map<String,String> opts,Path dir,Path scratch,Map<String,Object> m,
                        List<String> warnings) throws Exception {
        var panels = new LinkedHashMap<String,Integer>();
        var seen = new HashSet<List<String>>();
        boolean clipped = false;
        try (var t = open(counts,"Location","celltype","group1_counts","group2_counts","p");
             var table = output(dir,"points.tsv","panel","Location","celltype","L2Fchange","p","category","colour")) {
            for (var row : t) {
                String location = field(row,"Location"), label = field(row,"celltype");
                if (!seen.add(List.of(location,label))) throw new IOException("Repeated location and cell type");
                int panel = panels.computeIfAbsent(location,k -> panels.size()+1);
                double df = number(field(row,"group1_counts"),"DF density");
                double r = number(field(row,"group2_counts"),"R density");
                double p = number(field(row,"p"),"raw P");
                if (df<0 || r<0 || p<=0 || p>1) throw new IOException("Use nonnegative mean densities and 0 < p <= 1");
                double fc = Math.log(df+1)/Math.log(2) - Math.log(r+1)/Math.log(2);
                boolean up = fc>0 && p<.05, down = fc<0 && p<.05;
                table.printRecord(panel,location,label,fc,p,up?"DF":down?"R":"NS",up?"#ba181b":down?"#1a659e":"#d3d3d3");
                if (-Math.log10(p)>5.5) clipped = true;
            }
        }
        if (panels.isEmpty()) throw new IOException("No density contrasts");
        run("volcano",opts,dir,scratch,dir.resolve("points.tsv"),m,warnings);
        Path pdf = dir.resolve("volcano.pdf"), index = dir.resolve("panels.txt");
        if (!Files.isRegularFile(pdf) || Files.size(pdf)<300 || !Files.isRegularFile(index)
                || !Files.readString(index).strip().equals(""+panels.size())) throw new IOException("Incomplete volcano panels");
        try (var stream = Files.newInputStream(pdf)) {
            if (!Arrays.equals(stream.readNBytes(5),new byte[]{'%','P','D','F','-'})) throw new IOException("Invalid PDF output");
        }
        if (clipped) warnings.add("WARNING. The paper's y limit is 5.5. Review points.tsv for values above this limit.");
        m.put("panels",panels.size());
    }
}
