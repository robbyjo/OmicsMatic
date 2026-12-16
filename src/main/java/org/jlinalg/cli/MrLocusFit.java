/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.integer;
import static org.jlinalg.cli.FollowupSupport.required;

/** Isolate Stan and admit only complete, well-mixed fits of the multi-instrument model. */
final class MrLocusFit {
    private MrLocusFit() {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings,
                    int n) throws Exception {
        int iterations = integer(opts, "iterations", 10000, 1000, 100000);
        int seed = integer(opts, "seed", 4321, 1, Integer.MAX_VALUE);
        int timeout = integer(opts, "timeout", 3600, 1, 86400);
        if (iterations % 2 != 0) throw new IOException("Choose an even iteration count for half warmup");
        if ((long) n * iterations > 4_000_000)
            throw new IOException("Large Stan fit. Review the independent signals and use fewer iterations per chain");
        Path rscript = Path.of(required(opts,"rscript")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(rscript) || !Files.isExecutable(rscript))
            throw new VariantScoreAnalysis.Unavailable("Set --rscript to the executable path. Install R where permitted");
        Pin executable = Pin.read(rscript);
        manifest.put("chains",4);
        manifest.put("iterations_per_chain",iterations);
        manifest.put("seed",seed);
        manifest.put("warmup_per_chain",iterations / 2);
        manifest.put("adapt_delta",.99);
        manifest.put("max_treedepth",12);
        Path tmp = Files.createDirectory(dir.resolve("fit"));
        Path driver = Files.writeString(tmp.resolve("mrlocus.R"), DRIVER);
        manifest.put("driver_sha256",FollowupSupport.hash(driver));
        Path log = tmp.resolve("r.log");
        int code = process(List.of(rscript.toString(),"--vanilla","mrlocus.R",
                Integer.toString(iterations), Integer.toString(seed)),log,tmp,timeout);
        executable.check();
        if (code == 3)
            throw new VariantScoreAnalysis.Unavailable("Install mrlocus 0.0.26 and compatible rstan where permitted. "
                    + "Check R_LIBS_USER with Rscript --vanilla. " + diagnostic(log));
        if (code != 0) throw new IOException("MRLocus fit failed. Check data, priors and Stan diagnostics. " + diagnostic(log));
        for (String name : List.of("parameters.tsv","chains.tsv","priors.tsv","versions.tsv","results.tsv"))
            if (!Files.isRegularFile(tmp.resolve(name))) throw new IOException("Incomplete MRLocus fit. Missing " + name);
        check(tmp,n,iterations);
        for (String name : List.of("parameters.tsv","chains.tsv","priors.tsv","versions.tsv","results.tsv"))
            Files.move(tmp.resolve(name),dir.resolve(name));
        FollowupSupport.removeTree(tmp);
        warnings.add("INTERPRETATION. Verify instrument validity, matched ancestry, allele strand, LD scale and sample "
                + "overlap before interpretation. A posterior slope alone cannot establish causality.");
    }

    static void check(Path tmp, int n, int iterations) throws IOException {
        String guidance = " Inspect instrument coding and priors. Increase iterations if needed before interpreting the fit";
        Set<String> params = new HashSet<>(Set.of("alpha","sigma","lp__"));
        for (int i = 1; i <= n; i++) {
            params.add("beta_a[" + i + "]");
            params.add("beta_b[" + i + "]");
        }
        try (var t = open(tmp.resolve("parameters.tsv"),"parameter","rhat","ess_bulk","ess_tail")) {
            for (var row : t) {
                String name = field(row,"parameter");
                double rhat = number(field(row,"rhat"),"R-hat");
                if (!params.remove(name) || rhat <= 0 || rhat >= 1.01
                        || number(field(row,"ess_bulk"),"bulk ESS") < 400
                        || number(field(row,"ess_tail"),"tail ESS") < 400)
                    throw new IOException("Failed R-hat or ESS check for " + name + "." + guidance);
            }
            if (!params.isEmpty()) throw new IOException("Missing Stan parameter diagnostics");
        }
        Set<String> chains = new HashSet<>(Set.of("1","2","3","4"));
        try (var t = open(tmp.resolve("chains.tsv"),"chain","draws","divergences","max_depth","ebfmi")) {
            for (var row : t) {
                String chain = field(row,"chain");
                if (!chains.remove(chain) || positive(field(row,"draws"),"draws") != iterations / 2
                        || number(field(row,"divergences"),"divergences") != 0
                        || positive(field(row,"max_depth"),"max_depth") >= 12
                        || number(field(row,"ebfmi"),"E-BFMI") < .3)
                    throw new IOException("Failed Stan chain diagnostics for chain " + chain + "." + guidance);
            }
            if (!chains.isEmpty()) throw new IOException("Missing Stan chains");
        }
        Set<String> estimates = new HashSet<>(Set.of("alpha","sigma"));
        try (var t = open(tmp.resolve("results.tsv"),"parameter","mean","sd","lower95","median","upper95")) {
            for (var row : t) {
                String name = field(row,"parameter");
                double mean = number(field(row,"mean"),"mean"), sd = number(field(row,"sd"),"sd");
                double low = number(field(row,"lower95"),"lower95"), high = number(field(row,"upper95"),"upper95");
                double median = number(field(row,"median"),"median");
                if (!estimates.remove(name) || sd <= 0 || low > median || median > high || low == high
                        || (name.equals("sigma") && (mean <= 0 || low < 0)))
                    throw new IOException("Invalid MRLocus posterior for " + name);
            }
            if (!estimates.isEmpty()) throw new IOException("Missing MRLocus posterior");
        }
    }

    private static final String DRIVER = """
            options(digits=17)
            args <- commandArgs(TRUE)
            iterations <- as.integer(args[1])
            seed <- as.integer(args[2])
            need <- c("mrlocus", "rstan")
            if (!all(vapply(need, requireNamespace, logical(1), quietly=TRUE)) ||
                as.character(packageVersion("mrlocus")) != "0.0.26" ||
                !all(c("Rhat","ess_bulk","ess_tail") %in% getNamespaceExports("rstan"))) {
                message("Require mrlocus 0.0.26 and rstan with Rhat, ess_bulk and ess_tail")
                quit(status=3)
            }
            emit <- function(x, file) write.table(x, file, sep="\\t", quote=FALSE, row.names=FALSE)
            emit(data.frame(package=c("R",need),
                 version=c(as.character(getRversion()),vapply(need,function(p) as.character(packageVersion(p)), ""))),
                 "versions.tsv")
            options(warn=2)
            d <- read.delim("../instruments.tsv", colClasses=c(rep("character",5),rep("numeric",4)))
            if (all(d$beta_outcome == 0))
                stop("All outcome effects are zero. Check beta_outcome and rounding before estimating prior scales.")
            input <- list(beta_hat_a=d$beta_exposure, beta_hat_b=d$beta_outcome,
                          sd_a=d$se_exposure, sd_b=d$se_outcome)
            leads <- mrlocus::extractForSlope(input, plot=FALSE)
            stopifnot(identical(input, leads), nrow(d) >= 2L)
            fit <- mrlocus::fitSlope(leads, iter=iterations, chains=4, cores=1, seed=seed,
                                    refresh=0, control=list(adapt_delta=.99, max_treedepth=12))
            p <- unlist(fit$priors)
            if (length(p) != 4L || any(!is.finite(p)) || any(p[c("sd_beta","sd_alpha","sd_sigma")] <= 0))
                stop("Invalid MRLocus prior scales. Check effect units, rounding and the exposure-outcome slope.")
            emit(data.frame(prior=names(p), value=p), "priors.tsv")
            chains <- rstan::get_sampler_params(fit$stanfit, inc_warmup=FALSE)
            stopifnot(length(chains)==4L)
            emit(do.call(rbind,lapply(seq_along(chains), function(k) {
                m <- chains[[k]]
                e <- m[,"energy__"]
                data.frame(chain=k,draws=nrow(m),divergences=sum(m[,"divergent__"]),
                           max_depth=max(m[,"treedepth__"]),ebfmi=mean(diff(e)^2)/var(e))
            })), "chains.tsv")
            a <- rstan::extract(fit$stanfit, permuted=FALSE, inc_warmup=FALSE)
            stopifnot(all(is.finite(a)), dim(a)[1]==iterations/2, dim(a)[2]==4L)
            emit(data.frame(parameter=dimnames(a)[[3]],rhat=apply(a,3,rstan::Rhat),
                            ess_bulk=apply(a,3,rstan::ess_bulk),ess_tail=apply(a,3,rstan::ess_tail)),
                 "parameters.tsv")
            emit(do.call(rbind,lapply(c("alpha","sigma"), function(name) {
                z <- as.numeric(a[,,name])
                data.frame(parameter=name,mean=mean(z),sd=sd(z),lower95=quantile(z,.025),
                           median=median(z),upper95=quantile(z,.975))
            })), "results.tsv")
            """;
}
