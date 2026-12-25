/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.StudyRegressionDesign.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Opt-in extended-support beta regression for exact zero and one observations. */
final class StudyExtendedBeta {
    private StudyExtendedBeta() {}

    private static final String PROGRAM = """
            args <- commandArgs(TRUE)
            unavailable <- function(s) {message(s); quit(status=3)}
            if (args[1] != "-") {
                if (!dir.exists(args[1])) unavailable("Restore the --library R package directory")
                .libPaths(c(args[1],.libPaths()))
            }
            for (name in c("betareg","statmod","numDeriv")) {
                if (!requireNamespace(name,quietly=TRUE))
                    unavailable(paste("Install",name,"and its dependencies for this Rscript"))
            }
            if (packageVersion("betareg") != "3.2-6")
                unavailable("Supply betareg 3.2-6 using --library")
            options(digits=17,warn=1)
            d <- read.delim("numeric.tsv",check.names=FALSE,colClasses="numeric")
            fit <- betareg::betareg(y ~ .,data=d,dist="xbetax",
                                    control=betareg::betareg.control(maxit=as.integer(args[2])))
            if (!isTRUE(fit$converged) || !identical(fit$dist,"xbetax"))
                stop("The extended-support fit did not converge. Check the model and --maxiter")
            sm <- summary(fit)
            co <- sm$coefficients
            stopifnot(identical(names(co),c("mu","phi","nu")),
                      identical(rownames(co$mu),c("(Intercept)",names(d)[-1])),
                      nrow(co$phi)==1L,nrow(co$nu)==1L)
            params <- predict(fit,type="parameters")
            stopifnot(nrow(params)==nrow(d),all(params$phi>0),all(params$nu>0))
            emit <- function(data,path) write.table(data,path,quote=FALSE,row.names=FALSE,sep="\\t")
            m <- rbind(co$mu,co$phi,co$nu)
            emit(data.frame(estimate=m[,1],se=m[,2]),"parameters.tsv")
            emit(data.frame(fitted=fitted(fit),precision=params$phi,mu=params$mu,nu=params$nu),"response.tsv")
            emit(data.frame(ll=as.numeric(logLik(fit)),aic=AIC(fit),n=nrow(d),p=nrow(m)),"summary.tsv")
            emit(data.frame(R=as.character(getRversion()),betareg=packageDescription("betareg")$Version,
                            statmod=as.character(packageVersion("statmod")),
                            numDeriv=as.character(packageVersion("numDeriv")),quadrature=fit$control$quad,
                            optim_counts=unname(fit$optim$counts[1])),"runtime.tsv")
            """;

    static void fit(Spec spec, Matrix m, double[] y, Path dir, Map<String,String> opts,
                    Map<String,Object> manifest, List<String> warnings) throws Exception {
        int p = m.columns().size(), n = m.rows().size();
        if (n <= p+2) throw new IOException("Insufficient observations for extended-support beta regression");
        int limit = positive(opts.getOrDefault("maxiter","5000"),"maxiter");
        String library = opts.containsKey("library") ? Path.of(opts.get("library")).toAbsolutePath().toString() : "-";
        Path log = dir.resolve("betareg.log"), program = dir.resolve("extended.R");
        String[] fields = new String[p];
        fields[0] = "y";
        for (int j=1; j<p; j++) fields[j] = "x"+j;
        // Pass the selected, already contrast-coded numeric fields only. Never evaluate user-supplied labels.
        try (var table = output(dir,"numeric.tsv",fields)) {
            for (int i=0; i<n; i++) {
                Object[] row = new Object[p];
                row[0] = y[i];
                for (int j=1; j<p; j++) row[j] = m.x()[i][j];
                table.printRecord(row);
            }
        }
        Files.writeString(program,PROGRAM);
        int code = process(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),
                "--vanilla",program.toAbsolutePath().toString(),library,Integer.toString(limit)),
                log,dir,FollowupSupport.integer(opts,"timeout",3600,1,604800));
        if (code==3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log));
        if (code!=0) throw new IOException("betareg xbetax failed. " + diagnostic(log));
        readFit(spec,m,y,dir);
        if (Files.size(log)>0) warnings.add("R diagnostics in betareg.log. " + diagnostic(log));
        warnings.add("Boundary observations retained. Review the xbetax fit in runtime.tsv. Coefficients describe the latent mu, while fitted values are expected observed responses.");
        manifest.put("model","betareg 3.2-6 xbetax with logit mu and identity-linked phi");
        for (String file : List.of("numeric.tsv","parameters.tsv","response.tsv","extended.R","summary.tsv"))
            Files.delete(dir.resolve(file));
    }

    private static void readFit(Spec spec, Matrix m, double[] y, Path dir) throws IOException {
        int p = m.columns().size(), n = y.length;
        double[] b = new double[p+2];
        int min = -1, max = -1;
        try (var table = open(dir.resolve("parameters.tsv"),"estimate","se");
             var co = output(dir,"coefficients.tsv","component","term","estimate","se","z","p","lower","upper")) {
            var rows = table.getRecords();
            if (rows.size()!=p+2) throw new IOException("Wrong xbetax coefficient count");
            for (int j=0; j<p+2; j++) {
                var r = rows.get(j);
                b[j] = number(field(r,"estimate"),"coefficient");
                String term = j<p ? m.columns().get(j).name() : j==p ? "(phi)" : "Log(nu)";
                String block = j<p ? "mu" : j==p ? "precision" : "exceedance";
                String uncertainty = field(r,"se");
                if ("NA".equals(uncertainty) || "NaN".equals(uncertainty))
                    throw new IOException("Undefined standard error for " + term
                            + ". The optimizer converged but the covariance is unreliable. "
                            + "No model results retained. Inspect the design and boundary observations in R before interpreting this fit.");
                StudyRegressionModels.coefficient(co,block,term,b[j],number(uncertainty,"standard error for "+term));
                if (j<p && m.columns().get(j).term().equals(spec.extremes())) {
                    if (min<0 || b[j]<b[min]) min = j;
                    if (max<0 || b[j]>b[max]) max = j;
                }
            }
        }
        if (min>=0) {
            try (var table = output(dir,"extremes.tsv","position","term","estimate")) {
                table.printRecord("min",m.columns().get(min).name(),b[min]);
                table.printRecord("max",m.columns().get(max).name(),b[max]);
            }
        }
        try (var table = open(dir.resolve("response.tsv"),"fitted","precision","mu","nu");
             var predictions = output(dir,"estimates.tsv","row","id","observed","fitted","precision","mu","nu")) {
            var rows = table.getRecords();
            if (rows.size()!=n) throw new IOException("Wrong xbetax prediction count");
            for (int i=0; i<n; i++) {
                var r = rows.get(i);
                double f = number(field(r,"fitted"),"fitted response"), phi = number(field(r,"precision"),"precision");
                double mu = number(field(r,"mu"),"mu"), nu = number(field(r,"nu"),"nu");
                if (f<0 || f>1 || mu<=0 || mu>=1 || phi<=0 || nu<=0) throw new IOException("Invalid xbetax prediction");
                var obs = m.rows().get(i);
                predictions.printRecord(obs.row(),obs.id(),y[i],f,phi,mu,nu);
            }
        }
        try (var table = open(dir.resolve("summary.tsv"),"n","p","ll","aic");
             var fit = output(dir,"fit.tsv","rows","parameters","log_likelihood","aic","iterations")) {
            var rows = table.getRecords();
            if (rows.size()!=1) throw new IOException("Expected one xbetax fit");
            var r = rows.get(0);
            double ll = number(field(r,"ll"),"log likelihood"), aic = number(field(r,"aic"),"AIC");
            if (number(field(r,"n"),"n")!=n || number(field(r,"p"),"p")!=p+2
                    || Math.abs(2*(p+2-ll)-aic)>1e-9*Math.max(1,Math.abs(aic)))
                throw new IOException("Inconsistent xbetax model summary");
            fit.printRecord(n,p+2,ll,aic,"NA");
        }
        try (var table = open(dir.resolve("runtime.tsv"),"betareg","R","statmod","numDeriv")) {
            var rows = table.getRecords();
            if (rows.size()!=1 || !field(rows.get(0),"betareg").equals("3.2-6"))
                throw new IOException("Unexpected betareg version");
        }
    }
}
