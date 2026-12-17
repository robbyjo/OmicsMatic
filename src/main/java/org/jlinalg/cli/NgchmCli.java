/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.ZipFile;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** P225. Render existing inferCNV output with the original two heat map packages. */
final class NgchmCli {
    private NgchmCli() {}
    private static final Map<String,String> FILES=Map.of(
        "inferCNV.R","2b25f5fdf9665f382073255e44729ff38cca32f3862c158f91ebf58d43e475a2",
        "NextGenHeatMap.R","61da8fbd3735aece19495858d074a918b20d4a2e17769de03bcf087b4ccc8c62",
        "inferCNV_to_NGCHM.R","454f8bb1d0afecfb2f1477ad80064612b887007b5b8fb3011708e2884621446d",
        "ShaidyMapGen.jar","37478f0b66ae39c3bde6c1622e3aea1aa84c4b1a9f83b714caa3b5acae5a03d8");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                ngchm infercnv --object run.final.infercnv_obj --groups infercnv.observation_groupings.txt
                    --rscript FILE --r-library DIR --source DIR --out NEW [--title NGCHM]
                    [--low X --high Y] [--center 1] [--timeout 7200]
                Use a trusted inferCNV 1.14.2 fitted object and its four-column observation grouping file.
                See docs/literature/ngchm.md for the required NGCHM 0.13.0 library, Broad source and renderer.
                Open infercnv.ngchm locally. It includes sample labels and fitted values.
                SKIP3 missing prerequisites. FAIL2 invalid inputs, ordering, or renderer failure.""");
            return 0;
        }
        try {
            if (!args[0].equals("infercnv")) throw new IOException("Choose infercnv");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                Set.of("object","groups","rscript","r-library","source","out","title","low","high","center","timeout"));
            return VariantScoreAnalysis.execute("ngchm","infercnv",opt,out,err,(dir,m,w)->render(opt,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See ngchm --help.");
            return 2;
        }
    }
    static List<String> parameters(Map<String,String> opt) throws IOException {
        String title=opt.getOrDefault("title","NGCHM");
        if (!title.matches("[A-Za-z][A-Za-z0-9_-]{0,63}")) throw new IOException(
            "Begin --title with a letter. Use 1 to 64 ASCII letters, digits, hyphens and underscores");
        double center=number(opt.getOrDefault("center","1"),"center");
        List<String> p=new ArrayList<>(List.of(title,Double.toString(center)));
        if (opt.containsKey("low")!=opt.containsKey("high")) throw new IOException("Set --low and --high together");
        if (opt.containsKey("low")) {
            double low=number(opt.get("low"),"low"),high=number(opt.get("high"),"high");
            if (!(low<center && center<high)) throw new IOException("Require low < center < high");
            p.add(Double.toString(low));
            p.add(Double.toString(high));
        }
        return p;
    }
    private static Path path(Map<String,String> opt,String key) {
        return Path.of(FollowupSupport.required(opt,key)).toAbsolutePath().normalize();
    }
    static void checkArchive(Path file,String title) throws IOException {
        Set<String> names=new HashSet<>();
        int tiles=0;
        try (var zip=new ZipFile(file.toFile())) {
            var entries=zip.entries();
            while (entries.hasMoreElements()) {
                var entry=entries.nextElement();
                String key=entry.getName();
                if (!key.startsWith(title+"/") || !names.add(key) || key.contains("..") || key.contains("\\"))
                    throw new IOException("Unexpected heat map entry "+key);
                if (entry.isDirectory()) continue;
                if (entry.getSize()<=0) throw new IOException("Empty heat map entry "+key);
                if (key.endsWith(".tile")) {
                    if (entry.getSize()%4!=0) throw new IOException("Truncated map tile");
                    tiles++;
                }
                var crc=new java.util.zip.CRC32();
                try (var in=new java.util.zip.CheckedInputStream(zip.getInputStream(entry),crc)) {
                    if (in.transferTo(OutputStream.nullOutputStream())!=entry.getSize() || crc.getValue()!=entry.getCrc())
                        throw new IOException("Damaged entry "+key);
                }
            }
        }
        if (tiles==0 || !names.containsAll(List.of(title+"/mapData.json",title+"/mapConfig.json")))
            throw new IOException("Incomplete NGCHM archive");
    }
    private static void render(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> w) throws Exception {
        var settings=parameters(opt);
        int timeout=FollowupSupport.integer(opt,"timeout",7200,1,604800);
        var object=input(opt,"object");
        var groups=input(opt,"groups");
        Path r=path(opt,"rscript"),lib=path(opt,"r-library"),src=path(opt,"source");
        if (!Files.isRegularFile(r) || !Files.isDirectory(lib))
            throw new VariantScoreAnalysis.Unavailable("Install R and NGCHM 0.13.0. See docs/literature/ngchm.md");
        for (var e:FILES.entrySet()) {
            Path file=src.resolve(e.getKey());
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable(
                "Supply "+e.getKey()+" in --source. See docs/literature/ngchm.md");
            if (!FollowupSupport.hash(Files.copy(file,dir.resolve(e.getKey()))).equals(e.getValue()))
                throw new IOException("Unexpected checksum for "+e.getKey()+". Use the pinned unmodified file");
        }
        Path runner=Files.writeString(dir.resolve("render.R"),R);
        Path groupFile=Files.copy(groups.path(),dir.resolve("infercnv.observation_groupings.txt"));
        Path java=Path.of(System.getProperty("java.home"),"bin",File.separatorChar=='\\'?"java.exe":"java");
        List<String> cmd=new ArrayList<>(List.of(r.toString(),"--vanilla","render.R",object.path().toString(),
            lib.toString(),java.toString()));
        cmd.addAll(settings);
        Path log=dir.resolve("renderer.log");
        int rc=process(cmd,log,dir,timeout);
        if(rc==3 && Files.isRegularFile(dir.resolve("missing.txt")))
            throw new VariantScoreAnalysis.Unavailable(Files.readString(dir.resolve("missing.txt")).strip());
        if(rc!=0) throw new IOException("Heat map rendering failed. "+diagnostic(log));
        checkArchive(dir.resolve("infercnv.ngchm"),settings.get(0));
        for (String f:List.of("display-order.tsv","gene-order.tsv","render.json"))
            if (!Files.isRegularFile(dir.resolve(f)) || Files.size(dir.resolve(f))==0)
                throw new IOException("Missing verified heat map output "+f);
        groups.check();
        object.check();
        for(String f:FILES.keySet()) Files.delete(dir.resolve(f));
        Files.delete(groupFile);
        Files.delete(runner);
        m.put("input_sha256",Map.of("object",object.sha256(),"groups",groups.sha256()));
        m.put("runtime_files_sha256",FILES);
        m.put("settings",settings);
        w.add("Open infercnv.ngchm locally. It contains cell IDs and fitted data. Check the chromosome and group tracks against the exported order tables.");
        w.add("Review renderer.log and render.json for renderer warnings and color thresholds. The original analysis did not report a renderer version.");
    }

    private static final String R="""
        args <- commandArgs(TRUE)
        skip <- function(message) {
            writeLines(message,"missing.txt")
            quit(save="no",status=3L)
        }
        check <- function(ok,message) if (!isTRUE(ok)) stop(message,call.=FALSE)
        .libPaths(c(args[2],.Library))
        Sys.setenv(SHAIDYMAPGENJAVA=args[3], SHAIDYMAPGENARGS="-Djava.awt.headless=true")
        for (p in c("NGCHM","tsvio","jsonlite","RColorBrewer","futile.logger"))
            if (!requireNamespace(p,quietly=TRUE)) skip(paste("Install",p,"in --r-library. See ngchm.md"))
        if (packageVersion("NGCHM") != "0.13.0") skip("Install NGCHM 0.13.0 in --r-library")
        library(NGCHM)
        library(futile.logger)
        library(RColorBrewer)
        eval(parse(file="inferCNV.R")[[2]]) # Broad's S4 class declaration only
        source("NextGenHeatMap.R")
        source("inferCNV_to_NGCHM.R")
        obj <- readRDS(args[1])
        check(isS4(obj) && identical(as.character(attr(obj,"class")),"infercnv"),
              "Supply the trusted final infercnv object")
        # Resolve the serialized class using the pinned local definition.
        attr(obj,"class") <- attr(methods::new("infercnv"),"class")
        methods::validObject(obj)
        x <- obj@expr.data
        if (inherits(x,"Matrix")) x <- as.matrix(x)
        check(is.matrix(x) && is.numeric(x) && all(is.finite(x)),"Use a finite fitted expression matrix")
        obj@expr.data <- x
        genes <- rownames(x)
        cells <- colnames(x)
        valid <- function(v) length(v)>=2L && !anyNA(v) && all(nzchar(v)) &&
            !anyDuplicated(v) && !any(grepl('[[:cntrl:]"\\\\\\\\]',v))
        check(valid(cells) && valid(genes),"Use unique cell and gene IDs without control characters, quotes or backslashes")
        chr <- as.character(obj@gene_order[["chr"]])
        check(identical(genes,rownames(obj@gene_order)) && length(chr)==nrow(x) &&
              !anyNA(chr) && all(nzchar(chr)) && !anyDuplicated(rle(chr)$values),
              "Align gene positions exactly and keep chromosomes contiguous")
        ref <- obj@reference_grouped_cell_indices
        obs <- obj@observation_grouped_cell_indices
        indices <- function(g) unname(unlist(g))
        index <- c(indices(ref),indices(obs))
        check(length(indices(ref))>=2 && length(indices(obs))>=2 && is.numeric(index) &&
            identical(as.numeric(sort(index)),as.numeric(seq_along(cells))) &&
            valid(c(names(ref),names(obs))) && all(lengths(c(ref,obs))>0L),
            "Supply distinct named groups partitioning the matrix with at least two reference and two observation cells")
        groups <- read.table("infercnv.observation_groupings.txt",header=TRUE,check.names=FALSE)
        check(ncol(groups)==4 && setequal(rownames(groups),cells[indices(obs)]),
            "Supply the matching four-column inferCNV observation grouping file with cell IDs as row names")
        labels <- setNames(rep(names(c(ref,obs)),lengths(c(ref,obs))),cells[index])
        expected <- c(cells[indices(ref)],rev(rownames(groups)))
        center <- as.numeric(args[5])
        bounds <- if (length(args)==7) as.numeric(args[6:7]) else .get_average_bounds(t(x))
        check(all(is.finite(bounds)) && bounds[1]<center && bounds[2]>center,
            "Color limits must straddle the center. Check --low, --center and --high")
        ngchm(obj,out_dir=".",title=args[4],path_to_shaidyMapGen="ShaidyMapGen.jar",x.center=center,
            x.range=if(length(args)==7) bounds else NA)
        readMap <- function(part) {
            stream <- unz("infercnv.ngchm",paste0(args[4],"/map",part,".json"))
            on.exit(close(stream))
            jsonlite::fromJSON(paste(readLines(stream,warn=FALSE),collapse="\\n"))
        }
        data <- readMap("Data")
        config <- readMap("Config")$data_configuration$map_information
        r <- data$row_data$label$labels
        g <- data$col_data$label$labels
        a <- data$row_data$classifications$Annotation$values[r!=""]
        d <- data$row_data$classifications$Dendrogram$values[r!=""]
        cbar <- data$col_data$classifications$Chromosome$values[g!=""]
        check(identical(expected,r[r!=""]) && identical(genes,g[g!=""]) && identical(chr,cbar),
              "Upstream map lost or reordered identifiers or chromosome assignments. Inspect source formatting")
        check(identical(a,unname(labels[expected])),
              "Upstream positional annotation disagrees with cell IDs. Use observation grouping order consistent with the fitted groups")
        check(identical(tail(d,nrow(groups)),rev(as.character(groups[[1]]))),
              "Upstream dendrogram group labels disagree with the grouping file")
        write.table(data.frame(cell=expected,annotation=a,dendrogram=d),"display-order.tsv",
            quote=FALSE,sep="\\t",row.names=FALSE)
        write.table(data.frame(gene=genes,chromosome=chr),"gene-order.tsv",
            quote=FALSE,sep="\\t",row.names=FALSE)
        jsonlite::write_json(list(cells=ncol(x),genes=nrow(x),references=length(indices(ref)),
           renderer=config$builder_version,ngchm=as.character(packageVersion("NGCHM")),
           requested_thresholds=c(bounds[1],center,bounds[2]),
           rendered_thresholds=config$data_layer$dl1$color_map$thresholds),"render.json",
           auto_unbox=TRUE,pretty=TRUE,digits=16)
        """;
}
