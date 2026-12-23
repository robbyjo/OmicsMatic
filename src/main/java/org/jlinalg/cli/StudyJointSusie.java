/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Run the original SuSiE version in one process so all nine fits share the study's RNG stream. */
final class StudyJointSusie {
    private StudyJointSusie() {}
    private static final String NEED = "Provide --rscript FILE with susieR 0.12.35 and dependencies "
            + "(--library DIR if needed), supply --fits from the original scan, or skip the analysis";
    private static final String DRIVER = """
            args <- commandArgs(trailingOnly=TRUE)
            if (args[1] != "-") .libPaths(c(args[1],.Library),include.site=FALSE)
            if (!requireNamespace("susieR",quietly=TRUE) || packageVersion("susieR") != "0.12.35")
                quit(status=3)
            options(warn=1)
            n <- as.integer(args[2])
            readD <- function(name, count) {
                con <- file(name,"rb")
                on.exit(close(con))
                v <- readBin(con,what="double",n=count,endian="big")
                stopifnot(length(v)==count,all(is.finite(v)))
                v
            }
            z <- readD("z.bin",n)
            ld <- matrix(readD("ld.bin",as.double(n)*n),n,n,byrow=TRUE)
            set.seed(42)
            con <- file("result.tsv","wt")
            for (l in 2:10) {
                f <- tryCatch(susieR::susie_rss(z=z,R=ld,n=434646,L=l,coverage=.95,
                                  min_abs_corr=.1,max_iter=10000),
                              error=function(e) { message("L=",l," ",conditionMessage(e)); NULL })
                if (is.null(f)) {
                    writeLines(paste(l,"ERROR",0,"NA","NA",sep="\\t"),con)
                    next
                }
                a <- summary(f)$vars
                a <- a[order(a$variable),,drop=FALSE]
                stopifnot(nrow(a)==n,all(a$variable==seq_len(n)),all(is.finite(a$variable_prob)))
                tag <- if (isTRUE(f$converged)) "OK" else "NONCONVERGED"
                writeLines(paste(l,tag,a$variable,a$cs,sprintf("%.17g",a$variable_prob),sep="\\t"),con)
            }
            close(con)
            writeLines(c(R.version.string,as.character(packageVersion("susieR"))),"version.txt")
            writeLines(capture.output(sessionInfo()),"session.txt")
            """;

    static void fit(Path dir, List<StudyJointLeads.Variant> vars, double[][] ld, Map<String,String> opts,
                    Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path r = Path.of(opts.getOrDefault("rscript","")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(r) || !Files.isExecutable(r)) throw new VariantScoreAnalysis.Unavailable(NEED);
        String lib = "-";
        if (opts.containsKey("library")) {
            Path path = Path.of(opts.get("library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable(NEED);
            lib = path.toString();
        }
        int timeout = positive(opts.getOrDefault("timeout","3600"),"timeout");
        Path tmp = Files.createDirectory(dir.resolve("rss"));
        try (var z = binary(tmp.resolve("z.bin")); var matrix = binary(tmp.resolve("ld.bin"))) {
            for (var v : vars) z.writeDouble(v.beta()/v.se());
            for (var a : ld) for (double x : a) matrix.writeDouble(x);
        }
        Path script = Files.writeString(tmp.resolve("scan.R"),DRIVER);
        Path log = dir.resolve("runtime.log");
        manifest.put("rss_driver_sha256",FollowupSupport.hash(script));
        manifest.put("rss_seed",42);
        manifest.put("rss_sample_size",434646);
        int code = process(List.of(r.toString(),"--vanilla","scan.R",lib,Integer.toString(vars.size())),log,tmp,timeout);
        if (code == 3) throw new VariantScoreAnalysis.Unavailable(NEED);
        if (code != 0 || !Files.isRegularFile(tmp.resolve("result.tsv")) || !Files.isRegularFile(tmp.resolve("version.txt"))
                || !Files.isRegularFile(tmp.resolve("session.txt")))
            throw new IOException("SuSiE scan failed. Check the package, LD and summary input. " + diagnostic(log));
        List<String> version = Files.readAllLines(tmp.resolve("version.txt"));
        if (version.size()!=2 || !version.get(0).startsWith("R version ") || !version.get(1).equals("0.12.35"))
            throw new IOException("Unverified SuSiE version");
        manifest.put("R",version.get(0));
        manifest.put("susieR",version.get(1));
        try (var in = Files.newBufferedReader(tmp.resolve("result.tsv"));
             var out = output(dir,"fits.tsv","L","state","variant_id","cs","pip")) {
            for (int l=2; l<=10; l++) for (int j=0; j<vars.size(); j++) {
                String line = in.readLine();
                String[] fields = line == null ? new String[0] : line.split("\t",-1);
                if (fields.length!=5 || !fields[0].equals(Integer.toString(l)))
                    throw new IOException("Incomplete or reordered SuSiE result at L=" + l);
                if (j==0 && fields[1].equals("ERROR") && fields[2].equals("0")) {
                    out.printRecord(l,"ERROR","NA","NA","NA");
                    break;
                }
                if (!fields[2].equals(Integer.toString(j+1))) throw new IOException("Unexpected SuSiE variant order");
                out.printRecord(l,fields[1],vars.get(j).id(),fields[3],fields[4]);
            }
            if (in.readLine()!=null) throw new IOException("Additional SuSiE records");
        }
        Files.move(tmp.resolve("session.txt"),dir.resolve("session.txt"));
        FollowupSupport.removeTree(tmp);
        if (Files.size(log)>0) warnings.add("Review runtime.log for original SuSiE messages and diagnostics.");
    }

    private static DataOutputStream binary(Path path) throws IOException {
        return new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path)));
    }
}
