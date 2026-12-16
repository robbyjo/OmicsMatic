/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Run the original mice sampler on continuous measurements after cohort QC. */
final class StudyMice {
    private StudyMice() {}
    private static final String SETUP="Install mice 3.20.0 and its dependencies if permitted and supply --rscript FILE. Otherwise skip this analysis";
    private static final String DRIVER="""
        args <- as.integer(commandArgs(trailingOnly=TRUE))
        if (!requireNamespace("mice", quietly=TRUE) || packageVersion("mice") != "3.20.0") {
            message("Need mice 3.20.0 and dependencies")
            quit(status=3)
        }
        d <- read.delim("numeric.tsv", header=FALSE, colClasses="numeric", na.strings="NA", quote="", comment.char="")
        options(digits=17, warn=1)
        method <- ifelse(colSums(is.na(d))>0,"pmm","")
        f <- mice::mice(d, method=method, m=args[1], maxit=args[2], seed=args[3], donors=args[4], printFlag=FALSE)
        if (!is.null(f$loggedEvents)) {
            print(f$loggedEvents)
            stop("Predictors dropped or sampler events recorded. Review collinearity and missingness.")
        }
        stopifnot(all(f$method == method), f$iteration == args[2], f$m == args[1])
        for (i in seq_len(f$m)) {
            z <- as.matrix(mice::complete(f, i))
            stopifnot(identical(dim(z),dim(d)), all(is.finite(z)), all(z[!is.na(d)]==as.matrix(d)[!is.na(d)]))
            write.table(matrix(sprintf("%.17g",z),nrow=nrow(z)),paste0(i,".tsv"),sep="\\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
        }
        writeLines(c(R.version.string,as.character(packageVersion("mice")),as.character(f$m),as.character(f$iteration)),"version.txt")
        toTable <- function(a) as.data.frame.table(a, responseName="value",stringsAsFactors=FALSE)
        diag <- toTable(f$chainMean)
        diag$variance <- toTable(f$chainVar)$value
        names(diag) <- c("variable","iteration","chain","mean","variance")
        write.table(diag[diag$variable %in% names(d)[method=="pmm"],],"chains.tsv",quote=FALSE,row.names=FALSE,sep="\\t")
        """;

    static void run(Path input,Path dir,Map<String,String> opts,Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        int m=positive(opts.getOrDefault("imputations","5"),"imputations");
        int iterations=positive(opts.getOrDefault("iterations","5"),"iterations");
        int donors=positive(opts.getOrDefault("donors","5"),"donors");
        int seed=positive(opts.getOrDefault("seed","1998"),"seed");
        int timeout=positive(opts.getOrDefault("timeout-seconds","3600"),"timeout-seconds");
        if (m<2) throw new IOException("Provide at least two imputations");
        var tmp=Files.createDirectory(dir.resolve("runtime"));
        List<String> columns;
        var ids=new LinkedHashSet<String>();
        int[] missing;
        try (var table=open(input,"id");var w=Files.newBufferedWriter(tmp.resolve("numeric.tsv"))) {
            columns=table.getHeaderNames().stream().filter(s -> !s.equals("id")).toList();
            if (columns.size()<2) throw new IOException("Supply at least two numeric columns in addition to id");
            missing=new int[columns.size()];
            for (var row:table) {
                if (!ids.add(field(row,"id"))) throw new IOException("Use a unique id for each participant");
                for (int j=0;j<columns.size();j++) {
                    if (j>0) w.write('\t');
                    String value=field(row,columns.get(j));
                    if (value.equals("NA")) {
                        missing[j]++;
                        w.write("NA");
                    } else w.write(Double.toString(number(value,columns.get(j))));
                }
                w.newLine();
            }
        }
        if (Arrays.stream(missing).sum()==0) throw new IOException("No missing measurements. Mark missing cells as NA");
        for (int j=0;j<columns.size();j++) if (ids.size()-missing[j]<Math.max(donors,columns.size()+1))
            throw new IOException("Too few observed values for the donor pool and predictors in "+columns.get(j));
        Path r=Path.of(opts.getOrDefault("rscript","")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(r) || !Files.isExecutable(r)) throw new VariantScoreAnalysis.Unavailable(SETUP);
        Path script=Files.writeString(tmp.resolve("impute.R"),DRIVER);
        Path log=dir.resolve("runtime.log");
        manifest.put("sampler_sha256",FollowupSupport.hash(script));
        int code=process(List.of(r.toString(),"--vanilla","impute.R",""+m,""+iterations,""+seed,""+donors),log,tmp,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(SETUP);
        if (code!=0 || !Files.isRegularFile(tmp.resolve("version.txt")) || !Files.isRegularFile(tmp.resolve("chains.tsv")))
            throw new IOException("mice failed. Check predictor count, missingness, constant columns and collinearity. "+diagnostic(log));
        var version=Files.readAllLines(tmp.resolve("version.txt"));
        if (version.size()!=4 || !version.subList(1,4).equals(List.of("3.20.0",""+m,""+iterations)))
            throw new IOException("Inconsistent mice runtime or iteration count");
        manifest.put("R",version.get(0));
        manifest.put("mice",version.get(1));
        manifest.put("variables",columns);
        manifest.put("rows",ids.size());
        manifest.put("method","pmm");
        manifest.put("imputations",m);
        manifest.put("iterations",iterations);
        manifest.put("seed",seed);
        manifest.put("donors",donors);
        if (Files.size(log)>0) warnings.add("Read runtime.log for R messages before using these imputations.");
        try (var stats=output(dir,"results.tsv","variable","column","observed","missing","method")) {
            for (int j=0;j<columns.size();j++)
                stats.printRecord("V"+(j+1),columns.get(j),ids.size()-missing[j],missing[j],missing[j]==0?"observed":"pmm");
        }
        var header=new ArrayList<>(columns);
        header.add(0,"id");
        for (int chain=1;chain<=m;chain++) {
            var data=tmp.resolve(chain+".tsv");
            if (!Files.isRegularFile(data)) throw new IOException("Missing imputation "+chain);
            try (var rows=Files.newBufferedReader(data);
                 var original=Files.newBufferedReader(tmp.resolve("numeric.tsv"));
                 var result=output(dir,"complete-"+chain+".tsv",header.toArray(String[]::new))) {
                for (String id:ids) {
                    String line=rows.readLine();
                    if (line==null) throw new IOException("Truncated imputation "+chain);
                    String[] a=line.split("\t",-1),b=original.readLine().split("\t",-1);
                    if (a.length!=columns.size()) throw new IOException("Column count changed in imputation "+chain);
                    Object[] values=new Object[a.length+1];
                    values[0]=id;
                    for (int j=0;j<a.length;j++) {
                        double v=number(a[j],columns.get(j));
                        if (!b[j].equals("NA") && v!=Double.parseDouble(b[j]))
                            throw new IOException("An observed value changed in imputation "+chain);
                        values[j+1]=v;
                    }
                    result.printRecord(values);
                }
                if (rows.readLine()!=null) throw new IOException("Extra imputed records");
            }
        }
        Files.move(tmp.resolve("chains.tsv"),dir.resolve("chains.tsv"));
        FollowupSupport.removeTree(tmp);
        warnings.add("Review chains.tsv for drift and mixing. Fit each completed table separately and pool estimates with imputation uncertainty. Keep these participant-level files private.");
    }
}
