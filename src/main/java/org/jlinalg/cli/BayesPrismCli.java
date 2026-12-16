/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R046. Full bulk count deconvolution against a prepared human single-cell reference. */
final class BayesPrismCli {
    private BayesPrismCli() {}

    private static final String HELP = """
            bayesprism deconvolve --reference CELLS.tsv --mixture BULK.tsv --out NEW
              [--markers prepared|r046] [--rscript Rscript] [--seed 123] [--timeout 86400]
              Use BayesPrism 2.0 with one worker. Supply unquoted UTF-8 count matrices.
              CELLS: cell_id, cell_type, cell_state, followed by reference genes.
              Default prepared uses your markers. r046 selects markers from full counts.
              BULK: sample_id followed by gene columns in any order. Preserve the full
              bulk gene set for the R046 outlier screen. Counts are nonnegative integers.
              SKIP3. Restore missing inputs or install R and BayesPrism 2.0.
              FAIL2. Check IDs, counts, marker overlap and execution diagnostics.
              Review WARNINGS.md, fractions.tsv and docs/bayesprism.md before interpretation.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("deconvolve")) throw new IllegalArgumentException("Use bayesprism deconvolve");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("reference","mixture","rscript","markers","seed","timeout","out"));
            return VariantScoreAnalysis.execute("bayesprism", "deconvolve", opts, out, err,
                    (dir,manifest,warnings) -> deconvolve(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See bayesprism --help.");
            return 2;
        }
    }

    private record Matrix(List<String> genes, Set<String> rows, Map<String,String> states, Set<String> retained) {}

    private static void check(boolean valid,String message) throws IOException {
        if (!valid) throw new IOException(message);
    }

    private static String label(String value) throws IOException {
        check(!value.isBlank() && value.equals(value.strip()) && !value.contains("\"")
                && !value.contains("\0") && !value.contains("\ufeff"),"Remove blank, padded or quoted identifiers");
        return value;
    }

    private static Matrix inspect(Path file, boolean reference) throws IOException {
        String[] prefix = reference ? new String[]{"cell_id","cell_type","cell_state"} : new String[]{"sample_id"};
        var rows = new LinkedHashSet<String>();
        var states = new LinkedHashMap<String,String>();
        var result = new LinkedHashSet<String>();
        try (var reader = Files.newBufferedReader(file)) {
            String[] head = reader.readLine().split("\t",-1);
            int offset = prefix.length;
            check(head.length>offset && Arrays.equals(prefix,Arrays.copyOf(head,offset)),
                    "Expected " + Arrays.toString(prefix) + " and gene columns in " + file);
            var names = new HashSet<String>();
            for (String h : head) check(names.add(label(h)),"Duplicate header " + h);
            int[] n = new int[head.length], count = new int[head.length];
            for (String s;(s=reader.readLine())!=null;) {
                String[] fields = s.split("\t",-1);
                check(fields.length==head.length,"Malformed matrix row " + (rows.size()+2));
                check(rows.add(label(fields[0])),"Duplicate row ID " + fields[0]);
                if (reference) {
                    String type = label(fields[1]), state = label(fields[2]);
                    check(!type.equals("sample_id") && !state.equals("sample_id"),"Reserved output label sample_id");
                    String prev = states.putIfAbsent(state,type);
                    check(prev==null || prev.equals(type),"Multiple cell types for state " + state);
                }
                long total = 0;
                for (int j=offset;j<head.length;j++) {
                    try {
                        count[j] = Integer.parseInt(fields[j]);
                        if (count[j]<0) throw new NumberFormatException();
                    } catch (NumberFormatException e) {
                        throw new IOException("Expected a nonnegative integer at row " + (rows.size()+1)
                                + ", gene " + head[j]);
                    }
                    total += count[j];
                }
                check(total>0,"Zero-count row " + fields[0]);
                for (int j=offset;j<head.length;j++)
                    if (reference ? count[j]>0 : 100L*count[j]>total) n[j]++;
            }
            check(!rows.isEmpty(),"No counts in " + file);
            if (reference) check(new HashSet<>(states.values()).size()>=2,"Supply at least two cell types");
            for (int j=offset;j<head.length;j++)
                if (reference ? n[j]>0 : 10L*n[j]<=rows.size()) result.add(head[j]);
            return new Matrix(Arrays.asList(head).subList(offset,head.length),rows,states,result);
        }
    }

    private static final String SCRIPT = """
            args <- commandArgs(trailingOnly=TRUE)
            if (!requireNamespace("BayesPrism",quietly=TRUE) ||
                as.character(packageVersion("BayesPrism")) != "2.0") {
                message("Install the pinned BayesPrism 2.0 package and dependencies.")
                quit(status=3)
            }
            suppressPackageStartupMessages(library(BayesPrism))
            load.counts <- function(path,k) {
                n <- length(strsplit(readLines(path,n=1L,warn=FALSE),"\\t",fixed=TRUE)[[1]])
                read.delim(path,check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="",
                           na.strings=NULL,colClasses=c(rep("character",k),rep("numeric",n-k)))
            }
            cells <- load.counts(args[1],3)
            bulk <- load.counts(args[2],1)
            ref <- as.matrix(cells[,-(1:3),drop=FALSE])
            mix <- as.matrix(bulk[,-1,drop=FALSE])
            rownames(ref) <- cells$cell_id
            rownames(mix) <- bulk$sample_id
            types <- cells$cell_type
            states <- cells$cell_state
            rm(cells,bulk)
            if (args[4]=="r046") {
                candidate <- cleanup.genes(input=ref,input.type="count.matrix",species="hs",
                                          gene.group=c("Rb","Mrp","other_Rb","chrM","MALAT1","chrX","chrY"),
                                          exp.cells=5)
                candidate <- select.gene.type(candidate,gene.type="protein_coding")
                stat <- get.exp.stat(sc.dat=ref[,colSums(ref>0)>3,drop=FALSE],
                                     cell.type.labels=types,cell.state.labels=states,
                                     pseudo.count=0.1,cell.count.cutoff=50,n.cores=1)
                ref <- select.marker(sc.dat=candidate,stat=stat,pval.max=0.05,lfc.min=0.1)
                if (!is.matrix(ref) || ncol(ref)<2) stop("Fewer than two reference markers survived. Review type and state coverage.")
            }
            selected <- colnames(ref)
            prism <- new.prism(reference=ref,mixture=mix,input.type="count.matrix",
                               cell.type.labels=types,cell.state.labels=states,key=NULL,
                               outlier.cut=0.01,outlier.fraction=0.1)
            if (any(rowSums(prism@mixture)==0)) stop("Zero shared counts for a bulk sample after filtering.")
            use <- colnames(prism@mixture)
            totals <- rowsum(rowSums(ref[,use,drop=FALSE]),states)
            if (any(totals<=0)) stop("Zero shared counts for a reference state after filtering.")
            rm(ref,mix)
            fit <- run.prism(prism=prism,n.cores=1,gibbs.control=list(seed=as.integer(args[3])))
            emit <- function(x,f) write.table(x,file=f,sep="\\t",quote=FALSE,row.names=FALSE)
            save.fractions <- function(theta,f) {
                emit(data.frame(sample_id=rownames(theta),theta,check.names=FALSE),f)
            }
            options(digits=17)
            save.fractions(get.fraction(bp=fit,which.theta="final",state.or.type="type"),"fractions.tsv")
            save.fractions(get.fraction(bp=fit,which.theta="first",state.or.type="state"),"initial-states.tsv")
            emit(data.frame(gene=selected),"markers.tsv")
            emit(data.frame(gene=use),"genes.tsv")
            emit(data.frame(R=as.character(getRversion()),BayesPrism=as.character(packageVersion("BayesPrism")),
                            seed=args[3],workers=1),"runtime.tsv")
            """;

    static void validateFractions(Path file,Set<String> samples,Set<String> labels) throws IOException {
        var seen = new LinkedHashSet<String>();
        try (var t = open(file,"sample_id")) {
            var names = t.getHeaderNames();
            check(names.get(0).equals("sample_id") && names.size()==labels.size()+1 && names.containsAll(labels),
                    "Unexpected BayesPrism fraction labels");
            for (var row : t) {
                String s = field(row,"sample_id");
                check(seen.add(s) && samples.contains(s),"Unexpected or repeated bulk sample " + s);
                double sum = 0;
                for (String key : labels) {
                    double v = number(field(row,key),"posterior fraction");
                    check(v>=0 && v<=1,"Fraction outside [0,1] for " + s);
                    sum += v;
                }
                check(Math.abs(sum-1)<=1e-8,"Fractions do not sum to one for " + s);
            }
        }
        check(List.copyOf(seen).equals(List.copyOf(samples)),"Missing or reordered bulk samples");
    }

    private static void deconvolve(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                    List<String> warnings) throws Exception {
        String markers = opts.getOrDefault("markers","prepared");
        check(markers.equals("prepared") || markers.equals("r046"),"Choose --markers prepared or r046");
        meta.put("markers",markers);
        int seed = positive(opts.getOrDefault("seed","123"),"seed");
        int timeout = FollowupSupport.integer(opts,"timeout",86400,1,604800);
        String executable = opts.getOrDefault("rscript","Rscript");
        if (Path.of(executable).getParent()!=null) executable = Path.of(executable).toAbsolutePath().normalize().toString();
        Pin cells = input(opts,"reference"), bulk = input(opts,"mixture");
        Matrix reference = inspect(cells.path(),true), mixture = inspect(bulk.path(),false);
        var shared = new LinkedHashSet<>(reference.retained());
        shared.retainAll(mixture.retained());
        check(shared.size()>=2,"Need at least two shared nonzero genes after the bulk outlier screen. Supply the full bulk matrix");
        var types = new LinkedHashSet<>(reference.states().values());
        meta.put("reference_sha256",cells.sha256());
        meta.put("mixture_sha256",bulk.sha256());
        meta.put("cells",reference.rows().size());
        meta.put("types",types.size());
        meta.put("states",reference.states().size());
        meta.put("samples",mixture.rows().size());
        meta.put("bulk_genes",mixture.genes().size());
        meta.put("bulk_outliers",mixture.genes().size()-mixture.retained().size());
        meta.put("reference_genes",reference.genes().size());
        meta.put("seed",seed);
        meta.put("workers",1);
        Path script = dir.resolve("deconvolve.R"), log = dir.resolve("engine.log");
        Files.writeString(script,SCRIPT);
        meta.put("driver_sha256",FollowupSupport.hash(script));
        cells.check();
        bulk.check();
        int rc = process(List.of(executable,"--vanilla","deconvolve.R",cells.path().toString(),
                bulk.path().toString(),Integer.toString(seed),markers),log,dir,timeout);
        cells.check();
        bulk.check();
        if (rc==3) throw new VariantScoreAnalysis.Unavailable(
                "Install BayesPrism 2.0 and dependencies for --rscript. See docs/bayesprism.md");
        if (rc!=0) throw new IOException("BayesPrism exit " + rc + ". Review counts and cell labels. " + diagnostic(log));
        for (String name : List.of("markers.tsv","genes.tsv","initial-states.tsv","fractions.tsv","runtime.tsv"))
            check(Files.isRegularFile(dir.resolve(name)),"Missing BayesPrism output " + name + ". Check the Rscript path");
        try (var t = open(dir.resolve("runtime.tsv"),"R","BayesPrism","seed","workers")) {
            var rows = t.getRecords();
            check(rows.size()==1 && field(rows.get(0),"BayesPrism").equals("2.0")
                    && field(rows.get(0),"seed").equals(Integer.toString(seed))
                    && field(rows.get(0),"workers").equals("1"),"Unexpected provider or sampling settings");
            meta.put("R_version",field(rows.get(0),"R"));
            meta.put("BayesPrism_version","2.0");
        }
        var selected = new LinkedHashSet<String>();
        try (var t = open(dir.resolve("markers.tsv"),"gene")) {
            for (var row : t) check(selected.add(field(row,"gene")),"Duplicate selected marker");
        }
        check(!selected.isEmpty() && new HashSet<>(reference.genes()).containsAll(selected),"Unknown R marker IDs");
        if (markers.equals("prepared"))
            check(reference.genes().equals(List.copyOf(selected)),"Prepared gene set changed");
        else
            warnings.add("WARNING. R046 marker selection uses the provider's pseudo.count spelling and one worker. Review markers.tsv and engine.log.");
        selected.retainAll(shared);
        var used = new LinkedHashSet<String>();
        try (var t = open(dir.resolve("genes.tsv"),"gene")) {
            for (var row : t) check(used.add(field(row,"gene")),"Duplicate retained gene");
        }
        check(used.size()>=2 && List.copyOf(selected).equals(List.copyOf(used)),"Unexpected gene filtering. Check reference and mixture headers");
        meta.put("genes_used",used.size());
        validateFractions(dir.resolve("fractions.tsv"),mixture.rows(),types);
        validateFractions(dir.resolve("initial-states.tsv"),mixture.rows(),reference.states().keySet());
        if (used.size()<100) warnings.add("WARNING. Fewer than 100 genes matched. Check gene identifiers and marker coverage.");
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(s -> s.toLowerCase(Locale.ROOT).contains("warning")))
                warnings.add("WARNING. Review provider warnings in engine.log and confirm the run settings in runtime.tsv.");
        }
    }
}
