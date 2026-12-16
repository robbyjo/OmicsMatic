/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Timed marginal epistasis scans for the runtime comparison in R013. */
final class MapitCli {
    private MapitCli() {}
    private static final String HELP = """
            mapit normal --input DATA.tsv --out NEW
              Native Java all-marker MAPIT normal test, quantitative trait, no extra covariates.
            mapit benchmark --input DATA.tsv --source DIR --rscript EXE --out NEW
              Supply original Standard Version MAPIT.R and MAPIT.cpp in DIR.
              Options --test hybrid|normal|davies|all (default hybrid), --threshold 0.05
              (hybrid only) and --timeout 259200 in seconds for the whole R process.
              Use a tab-separated header sample, trait, then one column per variant.
              Give unique IDs, continuous phenotypes and complete dosages in [0,2].
              Both commands standardize markers by sample SD. Dense sample matrices require ample RAM.
              SKIP3. Restore prerequisites. FAIL2. Correct inputs or settings and retry in a new directory.
              See docs/literature/mapit.md for tested versions and limitations.
            """;
    private static final List<String> TESTS = List.of("normal","hybrid","davies");
    private static final String R_SHA = "1e3e8fe2863e03ca2c88c5fd5d9609da2cbfedad4267ac5eda90e6542539428b";
    private static final String CPP_SHA = "e3c75b4e14ee0160b0d4a95b3db05de5c1fde98f3c6557d03a6aad34c910cc45";
    private record Data(List<String> labels, double[][] x, double[] y) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean bench = args[0].equals("benchmark");
            if (!bench && !args[0].equals("normal")) throw new IllegalArgumentException("Use normal or benchmark");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),bench
                    ? Set.of("input","source","rscript","test","threshold","timeout","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("mapit",args[0],opts,out,err,(dir,m,w) -> {
                var pin = input(opts,"input");
                Data data = read(pin.path());
                m.put("input_sha256",pin.sha256());
                m.put("individuals",data.y.length);
                m.put("variants",data.labels.size());
                m.put("model","Quantitative trait, standardized dosage, intercept and focal SNP");
                if (bench) benchmark(data,dir,opts,m,w);
                else normal(data,dir,w);
                pin.check();
                w.add("WARNING. Inspect signed PVE and raw two-sided p-values. Estimates are unconstrained. "
                        + "Runtime measures this machine and input only. Do not compare it directly to the R013 figure.");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mapit --help.");
            return 2;
        }
    }

    private static Data read(Path file) throws IOException {
        try (var t = open(file,"sample","trait")) {
            var names = t.getHeaderNames();
            if (names.size() < 4 || !names.subList(0,2).equals(List.of("sample","trait")))
                throw new IOException("Start with sample and trait and supply at least two markers");
            var labels = List.copyOf(names.subList(2,names.size()));
            for (String label : labels) if (label.isBlank() || label.matches("(?s).*[\\t\\r\\n].*"))
                throw new IOException("Supply nonblank single-line marker IDs");
            var ids = new HashSet<String>();
            var x = new ArrayList<double[]>();
            var y = new ArrayList<Double>();
            boolean continuous = false;
            boolean[] different = new boolean[labels.size()];
            for (var row : t) {
                if (!ids.add(field(row,"sample"))) throw new IOException("Repeated sample ID at row " + row.getRecordNumber());
                double trait = number(field(row,"trait"),"trait");
                if (trait != 0 && trait != 1) continuous = true;
                y.add(trait);
                double[] genotype = new double[labels.size()];
                for (int i = 0; i < genotype.length; i++) {
                    double v = number(row.get(i+2),"dosage");
                    if (v < 0 || v > 2) throw new IOException("Expected dosage in [0,2] for " + labels.get(i));
                    if (!x.isEmpty() && v != x.get(0)[i]) different[i] = true;
                    genotype[i] = v;
                }
                x.add(genotype);
            }
            if (x.size() < 5 || !continuous || y.stream().noneMatch(z -> z.doubleValue() != y.get(0)))
                throw new IOException("Supply at least five samples and a varying quantitative trait, not 0/1 labels");
            for (int i = 0; i < different.length; i++) if (!different[i])
                throw new IOException("Remove constant marker " + labels.get(i));
            return new Data(labels,x.toArray(double[][]::new),y.stream().mapToDouble(Double::doubleValue).toArray());
        }
    }

    private static void normal(Data data, Path dir, List<String> warnings) throws IOException {
        int n = data.y.length, m = data.labels.size(), issues = 0;
        long start = System.nanoTime();
        MapitNormal model = new MapitNormal(data.x);
        var results = new MapitNormal.Fit[m];
        double[] x = new double[n];
        for (int j = 0; j < m; j++) {
            for (int i = 0; i < n; i++) x[i] = data.x[i][j];
            results[j] = model.test(x,data.y);
        }
        double elapsed = (System.nanoTime()-start)/1e9;
        try (var table = output(dir,"results.tsv","marker","test","estimate","se","p","pve");
             var time = output(dir,"runtime.tsv","test","samples","markers","seconds")) {
            time.printRecord("java-normal",n,m,elapsed);
            for (int j = 0; j < m; j++) {
                var fit = results[j];
                table.printRecord(data.labels.get(j),"normal",fit.estimate(),fit.se(),fit.p(),fit.pve());
                if (!Double.isFinite(fit.p()) || !Double.isFinite(fit.pve()) || !(fit.se() > 0)
                        || !Double.isFinite(fit.se()) || fit.p() == 0) issues++;
            }
        }
        if (issues != 0) warnings.add("WARNING. " + issues + " results have zero p, invalid SE or nonfinite values. "
                + "Check the moment estimates and exclude unreliable rows before interpretation.");
    }

    private static void benchmark(Data data, Path dir, Map<String,String> opts, Map<String,Object> info,
                                  List<String> warnings) throws Exception {
        String test = opts.getOrDefault("test","hybrid");
        List<String> modes = test.equals("all") ? TESTS : List.of(test);
        if (!TESTS.containsAll(modes)) throw new IOException("Use --test normal, hybrid, davies or all");
        double threshold = FollowupSupport.number(opts,"threshold",.05);
        if (threshold < 0 || threshold > 1 || (opts.containsKey("threshold") && !modes.contains("hybrid")))
            throw new IOException("Use --threshold in [0,1] only for hybrid or all");
        int timeout = FollowupSupport.integer(opts,"timeout",259200,1,604800);
        String rscript = FollowupSupport.executable(FollowupSupport.required(opts,"rscript"));
        Path source = Path.of(FollowupSupport.required(opts,"source")).toAbsolutePath().normalize();
        Path staged = Files.createDirectory(dir.resolve("provider"));
        for (String name : List.of("MAPIT.R","MAPIT.cpp")) {
            Pin file = Pin.read(source.resolve(name));
            String expected = name.equals("MAPIT.R") ? R_SHA : CPP_SHA;
            if (!file.sha256().equals(expected))
                throw new VariantScoreAnalysis.Unavailable("Download the pinned Standard Version of " + name + " with original line endings");
            if (!FollowupSupport.hash(Files.copy(file.path(),staged.resolve(name))).equals(expected))
                throw new IOException("MAPIT source changed while copying");
            info.put(name+"_sha256",expected);
        }
        info.put("tests",modes);
        if (modes.contains("hybrid")) info.put("threshold",threshold);
        info.put("timeout_seconds",timeout);
        // Keep arbitrary identifiers out of the R process. Join rows by checked column position.
        try (var writer = Files.newBufferedWriter(staged.resolve("matrix.tsv"))) {
            for (int i = 0; i < data.y.length; i++) {
                writer.write(Double.toString(data.y[i]));
                for (double x : data.x[i]) { writer.write('\t'); writer.write(Double.toString(x)); }
                writer.newLine();
            }
        }
        Files.writeString(staged.resolve("run.R"),RUN);
        Path log = dir.resolve("provider.log");
        int exit = process(List.of(rscript,"--vanilla","run.R",String.join(",",modes),Double.toString(threshold)),
                log,staged,timeout);
        if (exit == 3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log));
        if (exit != 0) throw new IOException("R MAPIT exited " + exit + ". " + diagnostic(log));
        int issues = 0;
        try (var rows = open(staged.resolve("stats.tsv"),"index","test","p","pve");
             var time = open(staged.resolve("time.tsv"),"test","seconds");
             var results = output(dir,"results.tsv","marker","test","p","pve");
             var timings = output(dir,"runtime.tsv","test","samples","markers","seconds")) {
            var records = rows.iterator();
            var clocks = time.iterator();
            for (String mode : modes) {
                if (!clocks.hasNext()) throw new IOException("Missing runtime");
                var timing = clocks.next();
                double elapsed = number(field(timing,"seconds"),"runtime");
                if (!mode.equals(field(timing,"test")) || elapsed < 0) throw new IOException("Invalid MAPIT runtime");
                timings.printRecord(mode,data.y.length,data.labels.size(),elapsed);
                for (int j = 0; j < data.labels.size(); j++) {
                    if (!records.hasNext()) throw new IOException("Truncated MAPIT results");
                    var row = records.next();
                    if (!mode.equals(field(row,"test")) || positive(field(row,"index"),"index") != j+1)
                        throw new IOException("MAPIT marker order mismatch");
                    String p = field(row,"p"), pve = field(row,"pve");
                    if (invalid(p,true) || invalid(pve,false)) issues++;
                    results.printRecord(data.labels.get(j),mode,p,pve);
                }
            }
            if (records.hasNext() || clocks.hasNext()) throw new IOException("Unexpected extra MAPIT results");
        }
        if (issues > 0) warnings.add("WARNING. Check " + issues + " rows with nonfinite values, zero or invalid p-values. "
                + "The original routine does not expose Davies fault codes. Do not interpret these rows.");
        Files.move(staged.resolve("versions.txt"),dir.resolve("versions.txt"));
        FollowupSupport.removeTree(staged);
        warnings.add("WARNING. Inspect provider.log for R diagnostics. Use runtime.tsv for the original MAPIT calls only.");
    }

    private static boolean invalid(String v, boolean p) throws IOException {
        if (Set.of("NA","NaN","Inf","-Inf").contains(v)) return true;
        double x = number(v,"MAPIT value");
        return p && (x <= 0 || x > 1);
    }

    private static final String RUN = """
            args <- commandArgs(TRUE)
            modes <- strsplit(args[[1]], ",", fixed=TRUE)[[1]]
            threshold <- as.numeric(args[[2]])
            skip <- function(reason) {
              message("SKIP3. ", reason)
              quit(status=3)
            }
            pkgs <- c("doParallel","Rcpp","RcppArmadillo","CompQuadForm","truncnorm")
            missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
            if (length(missing)) skip(paste("Install working R packages",paste(missing,collapse=" ")))
            options(digits=17,warn=1)
            writeLines(c(R.version.string, paste(pkgs,vapply(pkgs,function(p) as.character(packageVersion(p)),""))),
                       "versions.txt")
            source("MAPIT.R")
            tryCatch(Rcpp::sourceCpp("MAPIT.cpp"),error=function(e)
              skip(paste("Check the R compiler, OpenMP and headers.",conditionMessage(e))))
            dat <- as.matrix(read.table("matrix.tsv",sep="\\t",header=FALSE,colClasses="numeric"))
            y <- dat[,1]
            X <- t(scale(dat[,-1]))
            rownames(X) <- paste0("snp",seq_len(nrow(X)))
            res <- list()
            times <- numeric(length(modes))
            for (i in seq_along(modes)) {
              mode <- modes[i]
              times[i] <- system.time({
                fit <- MAPIT(X,y,hybrid=mode=="hybrid",threshold=threshold,test=mode)
              })[["elapsed"]]
              stopifnot(length(fit$pvalues)==nrow(X),length(fit$pves)==nrow(X))
              res[[i]] <- data.frame(index=seq_len(nrow(X)),test=mode,p=unname(fit$pvalues),pve=unname(fit$pves))
            }
            write.table(do.call(rbind,res),"stats.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
            write.table(data.frame(test=modes,seconds=times),"time.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
            """;
}
