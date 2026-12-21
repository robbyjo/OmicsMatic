/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Independent raw-data multigroup ML fit via an installed OpenMx. */
final class TwinAceOpenMx {
    private final Path root;
    private final String executable;
    private final int timeout;
    private final Map<String,Object> manifest;
    private final List<String> warnings;

    TwinAceOpenMx(Path root, Map<String,String> options, Map<String,Object> manifest, List<String> warnings) {
        this.root = root;
        this.executable = FollowupSupport.executable(options.getOrDefault("rscript","Rscript"));
        this.timeout = FollowupSupport.integer(options,"timeout",300,1,86400);
        this.manifest = manifest;
        this.warnings = warnings;
    }

    TwinAceModel.Fit fit(TwinAceData.Sample sample, String model) throws Exception {
        Path dir = Files.createTempDirectory(root,"mx-");
        Path log = dir.resolve("r.log");
        try {
            Files.writeString(dir.resolve("fit.R"),SCRIPT);
            try (var writer = Files.newBufferedWriter(dir.resolve("pairs.txt"))) {
                for (int i = 0; i < sample.y().length; i++) {
                    writer.write(sample.mz()[i] ? "1" : "0");
                    for (double y : sample.y()[i]) writer.write(Double.isNaN(y) ? " NA" : " " + y);
                    for (double[] twin : sample.x()[i]) for (double x : twin) writer.write(" " + x);
                    writer.newLine();
                }
            }
            int status = process(List.of(executable,"--vanilla","fit.R",model),log,dir,timeout);
            if (status == 3) throw new VariantScoreAnalysis.Unavailable(
                    "R could not load OpenMx. Install OpenMx and its dependencies in the Rscript library or use --engine java");
            if (status != 0) throw new IOException("OpenMx failed. " + diagnostic(log));
            String message = diagnostic(log);
            if (!message.isBlank() && !warnings.contains(message)) warnings.add(message);
            Path file = dir.resolve("fit.txt");
            if (!Files.isRegularFile(file)) throw new IOException("OpenMx returned no estimates");
            var fields = Files.readAllLines(file);
            double[] b = new double[sample.x()[0][0].length];
            if (fields.size() != 5 + b.length || fields.get(0).isBlank())
                throw new IOException("Incomplete OpenMx results");
            Object version = manifest.put("openmx_version",fields.get(0));
            if (version != null && !version.equals(fields.get(0))) throw new IOException("OpenMx version changed");
            for (int i = 0; i < b.length; i++) b[i] = number(fields.get(5+i),"beta");
            return new TwinAceModel.Fit(number(fields.get(1),"A"),number(fields.get(2),"C"),
                    number(fields.get(3),"E"),b,number(fields.get(4),"minus2ll"));
        } finally {
            FollowupSupport.removeTree(dir);
        }
    }

    // Labels are shared across MZ and DZ. Scale internally, then restore parameters and likelihood.
    private static final String SCRIPT = """
            if (!requireNamespace("OpenMx", quietly=TRUE)) quit(status=3)
            library(OpenMx)
            mxOption(NULL, "Number of Threads", 1)
            mxOption(NULL, "Default optimizer", "SLSQP")
            mxOption(NULL, "Calculate Hessian", "No")
            mxOption(NULL, "Standard Errors", "No")
            whichModel <- commandArgs(TRUE)[1]
            d <- as.matrix(read.table("pairs.txt", colClasses="numeric"))
            p <- (ncol(d)-3)/2
            obs <- c(d[,2],d[,3])
            use <- is.finite(obs)
            xx <- rbind(d[,3+seq_len(p),drop=FALSE],d[,3+p+seq_len(p),drop=FALSE])
            mu <- mean(obs[use])
            sigma <- sd(obs[use])
            stopifnot(is.finite(sigma), sigma>0)
            centers <- rep(0,p)
            scales <- rep(1,p)
            if (p>1) {
                centers[-1] <- colMeans(xx[use,-1,drop=FALSE])
                scales[-1] <- apply(xx[use,-1,drop=FALSE],2,sd)
                if (!all(is.finite(scales) & scales>0)) stop("Constant or invalid covariate")
                xx <- scale(xx,center=centers,scale=scales)
                xx[!use,-1] <- 0
            }
            if (sum(use)<=p || qr(xx[use,,drop=FALSE])$rank<p) stop("Insufficient or singular covariate design")
            i <- seq_len(nrow(d))
            dat <- as.data.frame(cbind((d[,2:3]-mu)/sigma,xx[i,,drop=FALSE],xx[i+nrow(d),,drop=FALSE]))
            names(dat) <- c("y1","y2",paste0("x",seq_len(2*p)))
            bl <- paste0("beta",seq_len(p))
            component <- function(n) {
                active <- grepl(n,whichModel,fixed=TRUE)
                mxMatrix("Full",1,1,free=active,values=if(active) 1/nchar(whichModel) else 0,
                         lbound=if(n=="E") 1e-12 else 0,labels=if(active) paste0("v",n) else NA_character_,name=n)
            }
            group <- function(name,kind,k) {
                mxModel(name, mxData(dat[d[,1]==kind,,drop=FALSE],type="raw"),
                    component("A"),component("C"),component("E"),
                    mxMatrix("Full",1,1,values=k,free=FALSE,name="kin"),
                    mxMatrix("Full",2,p,labels=matrix(paste0("data.",names(dat)[-(1:2)]),2,p,byrow=TRUE),name="X"),
                    mxMatrix("Full",p,1,free=TRUE,values=0,labels=bl,name="B"),
                    mxAlgebra(t(X%*%B),name="means"),
                    mxAlgebra(A+C+E,name="V"),mxAlgebra(kin%*%A+C,name="K"),
                    mxAlgebra(rbind(cbind(V,K),cbind(K,V)),name="covariance"),
                    mxExpectationNormal(covariance="covariance",means="means",dimnames=c("y1","y2")),
                    mxFitFunctionML())
            }
            model <- mxModel("Twin",group("MZ",1,1),group("DZ",0,0.5),mxFitFunctionMultigroup(c("MZ","DZ")))
            fit <- mxRun(model,silent=TRUE)
            if (fit$output$status$code!=0) stop("Review convergence. OpenMx status ",fit$output$status$code)
            pars <- omxGetParameters(fit)
            v <- c(vA=0,vC=0,vE=0)
            v[intersect(names(v),names(pars))] <- pars[intersect(names(v),names(pars))]
            if (v["vE"]<=1.01e-12) stop("Singular residual variance")
            b <- pars[bl]*sigma/scales
            b[1] <- b[1]+mu-sum(b*centers)
            values <- c(v*sigma^2,fit$output$fit+2*sum(use)*log(sigma),b)
            stopifnot(all(is.finite(values)))
            writeLines(c(as.character(packageVersion("OpenMx")),sprintf("%.17g",values)),"fit.txt")
            """;
}
