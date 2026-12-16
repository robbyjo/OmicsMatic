/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R002, Fair et al. Four-parameter log-logistic fits to complete numeric measurements. */
final class DrcCli {
    private DrcCli() {}
    private static final String HELP = """
            drc fit --input MEASUREMENTS.tsv --rscript PATH --out NEW
              [--provider-version 3.0-1|4.0-0] [--timeout 3600]
              Columns: feature, response (log2cpm or psi), dose (nonnegative nM), value.
              Use normalized log2 CPM or fractional PSI, one row per observation. Gzip is supported.
              Fit each feature and response with drc::drm and LL.4. Report coefficients and
              predicted means at 0, 100 and 3160 nM with standard errors. Default drc 3.0-1.
              Check curves.tsv for rejected fits. Partial success includes WARNINGS.md.
              SKIP3. Restore the input, Rscript and selected drc package with its dependencies.
              FAIL2. Correct malformed inputs or unsuccessful fits. Retry with a new --out.
              See docs/literature/drc.md for the source bounds and version notes.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!"fit".equals(args[0])) throw new IllegalArgumentException("Choose drc fit");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input","rscript","provider-version","timeout","out"));
            return VariantScoreAnalysis.execute("drc","fit",opts,out,err,
                    (dir,m,w) -> fit(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See drc --help.");
            return 2;
        }
    }

    record Key(String feature, String response) {}
    static final class Curve {
        final Key key;
        final int index;
        final Set<Double> doses = new HashSet<>();
        int observations;
        Curve(Key key, int index) { this.key = key; this.index = index; }
    }

    // Use numeric ids at the R boundary. Literal feature names stay in Java.
    static List<Curve> prepare(Path file, Path scratch) throws IOException {
        var curves = new LinkedHashMap<Key,Curve>();
        try (var table = open(file,"feature","response","dose","value");
             var data = Files.newBufferedWriter(scratch.resolve("data.tsv"))) {
            data.write("id\tpsi\tdose.nM\tvalue\n");
            for (var r : table) {
                String feature = field(r,"feature"), response = field(r,"response");
                if (!feature.strip().equals(feature) || feature.codePoints().anyMatch(Character::isISOControl))
                    throw new IOException("Remove surrounding spaces or control characters from feature at record " + r.getRecordNumber());
                boolean psi = "psi".equals(response);
                if (!psi && !"log2cpm".equals(response)) throw new IOException("Use response log2cpm or psi");
                double dose = number(field(r,"dose"),"dose");
                double value = number(field(r,"value"),"value");
                if (dose < 0) throw new IOException("Supply nonnegative doses in nM");
                if (psi && (value < 0 || value > 1)) throw new IOException("Supply PSI as a fraction in [0,1]");
                var curve = curves.computeIfAbsent(new Key(feature,response), k -> new Curve(k,curves.size()+1));
                curve.observations++;
                curve.doses.add(dose == 0 ? 0.0 : dose);
                data.write(curve.index + "\t" + (psi ? 1 : 0) + "\t" + dose + "\t" + value + "\n");
            }
        }
        if (curves.isEmpty()) throw new IOException("Supply at least one measurement");
        return List.copyOf(curves.values());
    }

    private static void fit(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w) throws Exception {
        String version = opts.getOrDefault("provider-version","3.0-1");
        if (!Set.of("3.0-1","4.0-0").contains(version))
            throw new IOException("Select --provider-version 3.0-1 or 4.0-0");
        int timeout = positive(opts.getOrDefault("timeout","3600"),"timeout");
        Pin observations = input(opts,"input");
        Path scratch = Files.createDirectory(dir.resolve("provider"));
        var curves = prepare(observations.path(),scratch);
        m.put("input_sha256", observations.sha256());
        m.put("curves", curves.size());
        m.put("provider", "drc " + version);
        m.put("model", "LL.4 mean, R002 released bounds");
        m.put("analysis_commit", "8ccd94865dd673c15b2d4b32e335a57fc038abd9");
        Pin executable = input(opts,"rscript");
        m.put("rscript_sha256", executable.sha256());
        m.put("script_sha256", FollowupSupport.hash(Files.writeString(scratch.resolve("fit.R"), SCRIPT)));
        Path log = dir.resolve("provider.log");
        int code = process(List.of(executable.path().toString(),"--vanilla","fit.R",version),log,scratch,timeout);
        if (code == 3) throw new VariantScoreAnalysis.Unavailable("Install drc " + version
                + " and dependencies for this Rscript. " + diagnostic(log));
        if (code != 0) throw new IOException("drc failed. Inspect the R configuration and measurements. " + diagnostic(log));
        observations.check();
        executable.check();
        Path versions = scratch.resolve("versions.txt"), result = scratch.resolve("fits.tsv");
        if (!Files.isRegularFile(result) || !Files.isRegularFile(versions)
                || !Files.readString(versions).replace("\r\n","\n").startsWith("drc " + version + "\n"))
            throw new IOException("Missing or inconsistent drc report. Verify the supplied Rscript");
        Files.copy(versions, dir.resolve("versions.txt"));
        if (Files.size(log) > 0)
            w.add("WARNING. R emitted diagnostics. Review provider.log. " + diagnostic(log));
        if (version.equals("4.0-0"))
            w.add("WARNING. drc 4.0-0 postdates R002. Check version sensitivity before comparing results.");
        if (curves.stream().anyMatch(c -> c.key.response.equals("psi")))
            w.add("WARNING. The published code uses fractional PSI with an upper-limit parameter bound of 100. "
                    + "Review the predictions and curve diagnostics before interpretation.");
        int fitted = publish(curves, result, dir, w);
        m.put("fitted",fitted);
        m.put("rejected",curves.size()-fitted);
        FollowupSupport.removeTree(scratch);
    }

    private static final String[] TERMS = {"Steepness","LowerLimit","UpperLimit","ED50"};
    private static final int[] TARGETS = {0,100,3160};

    static int publish(List<Curve> curves, Path result, Path dir, List<String> warnings) throws IOException {
        int complete = 0, notices = 0;
        String firstError = "";
        try (var reader = Files.newBufferedReader(result);
             var outcomes = output(dir,"curves.tsv","feature","response","observations","distinct_doses","status","diagnostic");
             var estimates = output(dir,"coefficients.tsv","feature","response","parameter","estimate","se");
             var predictions = output(dir,"predictions.tsv","feature","response","dose","prediction","se","extrapolated")) {
            for (var c : curves) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Incomplete drc output at curve " + c.index);
                String[] fields = line.split("\t",-1);
                if (fields.length < 4 || !fields[0].equals(Integer.toString(c.index))
                        || !fields[1].equals(Integer.toString(c.observations)))
                    throw new IOException("Mismatched drc curve or observation count at curve " + c.index);
                String feature = c.key.feature, response = c.key.response;
                var issues = new ArrayList<String>();
                if (!fields[3].isBlank()) issues.add(fields[3]);
                if (fields[2].equals("rejected")) {
                    if (fields.length != 4 || issues.isEmpty()) throw new IOException("Invalid rejection report");
                    if (firstError.isEmpty()) firstError = feature + " " + response + " " + fields[3];
                } else if (fields[2].equals("fitted") && fields.length == 18) {
                    if (c.observations <= 4 || c.doses.size() < 4) throw new IOException("Unidentifiable LL.4 fit");
                    double min = Collections.min(c.doses), max = Collections.max(c.doses);
                    for (int i=0; i<7; i++) {
                        double estimate = number(fields[4+i*2],"estimate");
                        double se = number(fields[5+i*2],"standard error");
                        if (se < 0) throw new IOException("Negative drc standard error");
                        if (i < TERMS.length) {
                            estimates.printRecord(feature,response,TERMS[i],estimate,se);
                        } else {
                            int target = TARGETS[i-TERMS.length];
                            boolean outside = target < min || target > max;
                            if (outside) issues.add("Extrapolation at " + target + " nM");
                            if (response.equals("psi") && (estimate < 0 || estimate > 1))
                                issues.add("PSI prediction outside [0,1] at " + target + " nM");
                            predictions.printRecord(feature,response,target,estimate,se,outside);
                        }
                    }
                    if (!issues.isEmpty()) notices++;
                    complete++;
                } else throw new IOException("Unknown or incomplete drc result for curve " + c.index);
                outcomes.printRecord(feature,response,c.observations,c.doses.size(),fields[2],String.join(" | ",issues));
            }
            if (reader.readLine() != null) throw new IOException("Extra drc output");
        }
        if (complete == 0) throw new IOException("No usable LL.4 fits. First rejection: " + firstError
                + ". Check dose coverage and response variation");
        if (complete < curves.size()) warnings.add("WARNING. Rejected " + (curves.size()-complete)
                + " curves. Check curves.tsv and review the input series before using partial results.");
        if (notices > 0) warnings.add("WARNING. Inspect curves.tsv for diagnostics on " + notices + " fitted curves.");
        return complete;
    }

    private static final String SCRIPT = """
            version <- commandArgs(trailingOnly=TRUE)[1]
            if (!requireNamespace("drc",quietly=TRUE) || packageDescription("drc")$Version != version) {
              message("Missing drc ",version," or its dependencies. Check R_LIBS_USER.")
              quit(status=3L)
            }
            suppressPackageStartupMessages(library(drc))
            writeLines(c(paste("drc",version),capture.output(sessionInfo())), "versions.txt", sep="\\n")
            x <- read.delim("data.tsv", colClasses=c("integer","integer","numeric","numeric"))
            args <- LL.4(names=c("Steepness","LowerLimit","UpperLimit","ED50"))
            fit_one <- function(z) {
              if (nrow(z) <= 4 || length(unique(z$dose.nM)) < 4)
                stop("Need at least five measurements at four distinct doses")
              if (length(unique(z$value)) == 1) stop("Constant response")
              if (z$psi[1] == 1L) {
                z$PSI <- z$value
                fit <- drm(PSI ~ dose.nM, data=z, fct=args, robust="mean",
                           lowerl=c(NA,0,NA,NA), upperl=c(NA,NA,100,NA))
              } else {
                z$Log2CPM <- z$value
                fit <- drm(Log2CPM ~ dose.nM, data=z, fct=args, robust="mean")
              }
              if (!isTRUE(fit$fit$convergence)) stop("Nonconverged LL.4 fit")
              co <- coef(summary(fit))[,c("Estimate","Std. Error"),drop=FALSE]
              pred <- predict(fit,data.frame(dose.nM=c(0,100,3160)),se.fit=TRUE)
              pred <- pred[,c("Prediction","SE"),drop=FALSE]
              if (nrow(co)!=4 || nrow(pred)!=3) stop("Unexpected output dimensions")
              v <- c(t(co), t(pred))
              if (any(!is.finite(v)) || any(v[seq(2,14,2)] < 0)) stop("Invalid estimate or standard error")
              sprintf("%.17g",v)
            }
            con <- file("fits.tsv","wt",encoding="UTF-8")
            analyze <- function(z) {
              notes <- character()
              v <- tryCatch(withCallingHandlers(fit_one(z), warning=function(w) {
                notes <<- c(notes,conditionMessage(w))
                invokeRestart("muffleWarning")
              }), error=function(e) {
                notes <<- c(notes,conditionMessage(e))
                NULL
              })
              status <- if (is.null(v)) "rejected" else "fitted"
              info <- gsub("[[:cntrl:]]"," ",paste(unique(notes),collapse=" | "))
              writeLines(paste(c(z$id[1],nrow(z),status,info,v),collapse="\\t"),con)
            }
            indices <- split(seq_len(nrow(x)), x$id)
            for (i in seq_along(indices)) analyze(x[indices[[as.character(i)]],,drop=FALSE])
            close(con)
            """;
}
