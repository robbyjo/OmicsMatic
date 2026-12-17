/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** P153 statistical comparisons on prepared, anonymized human observations. */
final class DirectNetCli {
    private DirectNetCli() {}
    private static final String HELP = """
            direct-net fit --input layout.tsv --counts counts.tsv --pairs pairs.tsv --overlap notebook|accepted
              --rscript EXE [--library DIR] [--timeout 3600] --out NEW
              Layout columns cell, cluster, then numeric embedding columns. Counts start with cell.
              Pairs specify response, predictor from the count columns. Supply the full preselected
              predictor panel for each response, one analysis cohort per run. Opaque IDs only.
              Requires FNN 1.1.4.1 and xgboost 1.7.9.1. Review neighborhoods.tsv for rejected trials.
            direct-net classify --input gains.tsv --out NEW
              Complete positive split gains normalized per response. Columns response, predictor, gain.
            direct-net benchmark --input pr_table.txt.gz --out NEW
              Recalculate DIRECTNET.Importance metrics from a released P153 precision-recall table.
            SKIP3. Restore unavailable inputs or the documented R packages where permitted.
            FAIL2. Inspect WARNINGS.md and correct data or options before retrying in a fresh directory.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = switch (args[0]) {
                case "fit" -> Set.of("input","counts","pairs","overlap","rscript","library","timeout","out");
                case "classify","benchmark" -> Set.of("input","out");
                default -> throw new IllegalArgumentException("Use fit, classify or benchmark");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("direct-net",args[0],opts,out,err,(dir,m,w) -> {
                Pin source = input(opts,"input");
                m.put("input_sha256",source.sha256());
                switch (args[0]) {
                    case "fit" -> fit(source,opts,dir,m,w);
                    case "classify" -> classify(source.path(),dir,m,false);
                    case "benchmark" -> benchmark(source.path(),dir,m,w);
                }
                source.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See direct-net --help.");
            return 2;
        }
    }

    private static String id(String v) throws IOException {
        if (!v.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*") || v.equals("NA"))
            throw new IOException("Supply nonmissing opaque identifiers without whitespace or delimiters");
        return v;
    }

    private record Pair(String response,String predictor) {}
    private static Pair pair(CSVRecord r) throws IOException {
        return new Pair(id(field(r,"response")),id(field(r,"predictor")));
    }

    private static double fraction(CSVRecord r,String col) throws IOException {
        double d = number(field(r,col),col);
        if (d<0 || d>1) throw new IOException(col+" outside [0,1]");
        return d;
    }

    private static double quantile(double[] sorted,double p) {
        double h=(sorted.length-1)*p;
        int i=(int)h;
        return sorted[i]+(h-i)*(sorted[(int)Math.ceil(h)]-sorted[i]);
    }

    private static int classify(Path source,Path dir,Map<String,Object> m,boolean allowEmpty) throws IOException {
        var gains = new LinkedHashMap<Pair,Double>();
        var sums = new HashMap<String,Double>();
        try (var rows = open(source,"response","predictor","gain")) {
            for (var row:rows) {
                Pair key = pair(row);
                double x = fraction(row,"gain");
                if (x<=0 || gains.put(key,x)!=null)
                    throw new IOException("Supply one positive normalized gain for each used predictor per response");
                sums.merge(key.response,x,Double::sum);
            }
        }
        if (gains.isEmpty() && !allowEmpty) throw new IOException("No split gains");
        if (sums.values().stream().anyMatch(s -> Math.abs(s-1)>1e-6))
            throw new IOException("Per-response gains must sum to one. Include the complete model before filtering pairs");
        try (var w = Files.newBufferedWriter(dir.resolve("importance.tsv"))) {
            w.write("response\tpredictor\tgain\tfunction_type\n");
            if (gains.isEmpty()) return 0;
            double[] xs = gains.values().stream().mapToDouble(Double::doubleValue).sorted().toArray();
            double hi = Math.max(.001,quantile(xs,.5)), lo = Math.min(.001,quantile(xs,.25));
            m.put("high_cutoff",hi);
            m.put("low_cutoff",lo);
            m.put("fitted_responses",sums.size());
            for (var entry:gains.entrySet()) {
                var k = entry.getKey();
                double x = entry.getValue();
                w.write(k.response+"\t"+k.predictor+"\t"+x+"\t"+(x>hi ? "HC" : x>lo ? "MC" : "LC")+"\n");
            }
        }
        return gains.size();
    }

    private static Set<String> matrix(Pin pin,Path file,boolean layout,Set<String> cells) throws IOException {
        try (var rows = open(pin.path(),"cell"); var wr=Files.newBufferedWriter(file)) {
            var h = rows.getHeaderNames();
            int start = layout ? 2 : 1;
            if (h.size()<=start || !h.get(0).equals("cell") || (layout && !h.get(1).equals("cluster")))
                throw new IOException("Layout needs cell, cluster and embedding columns. Counts must start with cell");
            for (String col:h) id(col);
            wr.write(String.join("\t",h)+"\n");
            for (var row:rows) {
                String key = id(field(row,"cell"));
                if (!cells.add(key)) throw new IOException("Duplicate cell "+key);
                wr.write(key);
                if (layout) wr.write("\t"+id(field(row,"cluster")));
                for (int j=start;j<h.size();j++) {
                    double x = number(field(row,h.get(j)),h.get(j));
                    if (!layout && (x<0 || x!=Math.floor(x) || x>Integer.MAX_VALUE))
                        throw new IOException("Supply nonnegative integer counts up to 2147483647");
                    wr.write("\t"+x);
                }
                wr.write("\n");
            }
            if (cells.isEmpty()) throw new IOException("Empty input matrix");
            return new HashSet<>(h.subList(start,h.size()));
        }
    }

    private static void fit(Pin layout,Map<String,String> opts,Path dir,Map<String,Object> m,List<String> w) throws Exception {
        Pin counts = input(opts,"counts"), pairs = input(opts,"pairs");
        String overlap = FollowupSupport.required(opts,"overlap");
        if (!Set.of("notebook","accepted").contains(overlap))
            throw new IOException("Specify notebook or accepted for --overlap");
        var cells = new HashSet<String>();
        var measured = new HashSet<String>();
        matrix(layout,dir.resolve("layout.txt"),true,cells);
        var columns = matrix(counts,dir.resolve("counts.txt"),false,measured);
        if (!cells.equals(measured)) throw new IOException("Layout and count cell IDs must match");
        var seen = new HashSet<Pair>();
        var targets = new HashSet<String>();
        var predictors = new HashSet<String>();
        try (var rows=open(pairs.path(),"response","predictor");
             var out=Files.newBufferedWriter(dir.resolve("pairs.txt"))) {
            out.write("response\tpredictor\n");
            for (var row:rows) {
                Pair p = pair(row);
                if (!seen.add(p) || !columns.contains(p.response) || !columns.contains(p.predictor))
                    throw new IOException("Check for duplicate pairs or unmatched matrix columns");
                targets.add(p.response);
                predictors.add(p.predictor);
                out.write(p.response+"\t"+p.predictor+"\n");
            }
        }
        if (seen.isEmpty() || !Collections.disjoint(targets,predictors))
            throw new IOException("Supply at least one pair, with disjoint response and predictor labels");
        counts.check();
        pairs.check();
        String library = opts.containsKey("library") ? Path.of(opts.get("library")).toAbsolutePath().toString() : "-";
        if (!library.equals("-") && !Files.isDirectory(Path.of(library)))
            throw new VariantScoreAnalysis.Unavailable("Provide an existing R package library with --library");
        Pin r = input(opts,"rscript");
        Path code=dir.resolve("analysis.R"), log=dir.resolve("runtime.log");
        Files.writeString(code,R);
        int status = process(List.of(r.path().toString(),"--vanilla",code.toAbsolutePath().toString(),library,overlap),
                log,dir,positive(opts.getOrDefault("timeout","3600"),"timeout"));
        r.check();
        if (status==3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log));
        if (status!=0) throw new IOException("R exited "+status+". "+diagnostic(log));
        for (String file:List.of("runtime.tsv","memberships.tsv","neighborhoods.tsv","models.tsv","gains.tsv"))
            if (!Files.isRegularFile(dir.resolve(file))) throw new IOException("R did not supply "+file);
        int used = classify(dir.resolve("gains.tsv"),dir,m,true);
        if (used<seen.size()) w.add((seen.size()-used)+" supplied pairs have no positive split gain. Check models.tsv.");
        int rejected=0;
        try (var rows=open(dir.resolve("neighborhoods.tsv"),"last_rejected","retained_trial")) {
            for (var row:rows) if (field(row,"last_rejected").equals("TRUE")) rejected++;
        }
        if (rejected>0) w.add(rejected+" clusters ended on an overlap rejection. The final trial was "
                +(overlap.equals("notebook")?"retained as in the notebook.":"discarded by request.")+" Inspect neighborhoods.tsv.");
        if (Files.size(log)>0) w.add("R emitted runtime messages. Review runtime.log.");
        for (String file:List.of("counts.txt","pairs.txt","layout.txt","analysis.R")) Files.delete(dir.resolve(file));
        m.put("rscript_sha256",r.sha256());
        m.put("counts_sha256",counts.sha256());
        m.put("pairs_sha256",pairs.sha256());
        m.put("overlap",overlap);
        m.put("cells",cells.size());
        m.put("pairs",seen.size());
    }

    private record Point(double alpha,double precision,double recall) {}

    private static void benchmark(Path file,Path dir,Map<String,Object> m,List<String> warnings) throws IOException {
        var points = new ArrayList<Point>();
        String cohort = null;
        try (var rows = open(file,"ExperimentCellType","pred_uid","alpha","precision","recall")) {
            for (var row:rows) {
                if (!field(row,"pred_uid").equals("DIRECTNET.Importance")) continue;
                String type=id(field(row,"ExperimentCellType"));
                if (cohort!=null && !type.equals(cohort)) throw new IOException("Benchmark one cohort per file");
                cohort=type;
                double recall = fraction(row,"recall");
                if (points.isEmpty()) {
                    if (!field(row,"alpha").equals("Inf") || !field(row,"precision").equals("NA") || recall!=0)
                        throw new IOException("Use the full precision-recall table with its Inf, NA, 0 initial row");
                    points.add(new Point(Double.POSITIVE_INFINITY,Double.NaN,0));
                } else {
                    double alpha=fraction(row,"alpha");
                    Point prev=points.get(points.size()-1);
                    if (alpha>=prev.alpha || recall<prev.recall)
                        throw new IOException("Require descending thresholds and nondecreasing recall");
                    points.add(new Point(alpha,fraction(row,"precision"),recall));
                }
            }
        }
        if (points.size()<3 || points.get(points.size()-1).recall!=1)
            throw new IOException("No complete DIRECTNET.Importance curve ending at recall 1");
        // Authors' integration excludes the last row and uses a left rectangle.
        Point previous = points.get(1), at = null;
        double auc = previous.recall*previous.precision;
        for (int i=1;i<points.size()-1;i++) {
            Point x = points.get(i);
            auc += (x.recall-previous.recall)*(previous.precision+x.precision)*.5;
            if (x.recall>=.70 && at==null) at=x;
            previous=x;
        }
        if (at==null) warnings.add("Recall never reaches 70% before the terminal point. Precision and threshold are NA.");
        Files.writeString(dir.resolve("benchmark.tsv"),"cohort\trows\tauprc\tmax_recall\tprecision70\tthreshold70\n"
                +cohort+"\t"+points.size()+"\t"+auc+"\t"+previous.recall+"\t"
                +(at==null ? "NA\tNA" : at.precision+"\t"+at.alpha)+"\n");
        m.put("terminal_excluded",true);
    }

    private static final String R = """
            args <- commandArgs(TRUE)
            if (args[1] != "-") .libPaths(c(args[1], .libPaths()))
            want <- c(FNN="1.1.4.1", xgboost="1.7.9.1")
            for (pkg in names(want)) {
                if (!requireNamespace(pkg, quietly=TRUE) || as.character(packageVersion(pkg)) != want[[pkg]]) {
                    message("Install ",pkg," ",want[[pkg]]," and dependencies in the selected R library where permitted")
                    quit(status=3)
                }
            }
            saveTable <- function(x, f) write.table(x, f, sep="\\t", quote=FALSE, row.names=FALSE)
            readTable <- function(f) read.delim(f, colClasses="character", check.names=FALSE,
                                               quote="", comment.char="", na.strings=character())
            saveTable(data.frame(R=as.character(getRversion()), FNN=want[[1]], xgboost=want[[2]]), "runtime.tsv")
            layout <- readTable("layout.txt")
            data <- readTable("counts.txt")
            pairs <- readTable("pairs.txt")
            data <- as.matrix(data[match(layout$cell, data$cell), -1, drop=FALSE])
            coords <- as.matrix(layout[, -(1:2), drop=FALSE])
            storage.mode(data) <- storage.mode(coords) <- "double"
            xnames <- unique(pairs$predictor)
            ynames <- unique(pairs$response)
            indicators <- data[, xnames, drop=FALSE] > 0
            measurements <- data[, ynames, drop=FALSE]
            neighborhoods <- list()
            audit <- list()
            for (cl in unique(layout$cluster)) {
                ix <- which(layout$cluster==cl)
                n <- length(ix)
                tried <- 0L
                rejected <- FALSE
                if (n<=50) {
                    sets <- list(ix)
                } else {
                    ns <- cbind(FNN::knn.index(coords[ix,,drop=FALSE], k=49),seq_len(n))
                    set.seed(123)
                    pool <- seq_len(n)
                    first <- sample.int(n,1)
                    chosen <- pool[first]
                    pool <- pool[-first]
                    while (length(pool)>0 && tried<n/25) {
                        tried <- tried+1L
                        i <- sample.int(length(pool),1)
                        trial <- pool[i]
                        pool <- pool[-i]
                        shared <- vapply(chosen, function(j) 100L-length(unique(c(ns[j,],ns[trial,]))), integer(1))
                        rejected <- max(shared)>=25
                        if (!rejected) chosen <- c(chosen,trial)
                    }
                    # The released notebooks materialize the final trial before checking overlap.
                    if (rejected && args[2]=="notebook") chosen <- c(chosen,trial)
                    sets <- lapply(chosen, function(i) ix[unique(ns[i,])])
                }
                neighborhoods <- c(neighborhoods,sets)
                audit[[length(audit)+1L]] <- data.frame(cluster=cl, cells=n, attempts=tried, used=length(sets),
                    last_rejected=rejected, retained_trial=rejected && args[2]=="notebook")
            }
            saveTable(do.call(rbind,audit),"neighborhoods.tsv")
            if (length(neighborhoods)<2) stop("Need at least two aggregated observations")
            saveTable(data.frame(block=rep(seq_along(neighborhoods),lengths(neighborhoods)),
                                cell=layout$cell[unlist(neighborhoods)]), "memberships.tsv")
            aggregateCounts <- function(m) do.call(rbind, lapply(neighborhoods, function(i)
                colSums(m[i,,drop=FALSE])))
            x <- aggregateCounts(indicators)
            y <- aggregateCounts(measurements)
            params <- list(eta=.3,max_depth=6,min_child_weight=1,subsample=1,colsample_bytree=1,lambda=1)
            models <- list()
            results <- list(data.frame(response=character(),predictor=character(),gain=numeric()))
            for (name in ynames) {
                vars <- pairs$predictor[pairs$response==name]
                used <- 0L
                if (length(unique(y[,name]))==1L) {
                    status <- "CONSTANT_RESPONSE"
                } else {
                    model <- xgboost::xgboost(params=params,data=x[,vars,drop=FALSE],label=y[,name],
                        nrounds=100,nthread=1,objective="reg:squarederror",verbose=0)
                    imp <- xgboost::xgb.importance(model=model)
                    if (nrow(imp)>0L) {
                        stopifnot(all(imp$Feature %in% vars))
                        imp <- imp[imp$Gain>0,]
                        used <- nrow(imp)
                        if (used) results[[length(results)+1L]] <- data.frame(response=name,
                            predictor=imp$Feature,gain=imp$Gain)
                    }
                    status <- if (used) "FIT" else "NO_SPLITS"
                }
                models[[length(models)+1L]] <- data.frame(response=name, supplied=length(vars),
                    used=used, status=status)
            }
            saveTable(do.call(rbind,models),"models.tsv")
            saveTable(do.call(rbind,results),"gains.tsv")
            """;
}
