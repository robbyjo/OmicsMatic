/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Optional reference-only training. Target scores and identifiers stay out of R. */
final class GenoPredFit {
    private GenoPredFit() {}

    private static final String SCRIPT = """
            if (!all(vapply(c("caret", "glmnet"), requireNamespace, logical(1), quietly=TRUE))) {
                message("Install caret and glmnet in the Rscript library.")
                quit(status=3)
            }
            library(caret)
            library(glmnet)
            tab <- read.delim("training.tsv", colClasses=c(POP="character"), na.strings=NULL)
            pop <- factor(tab$POP)
            if (any(make.names(levels(pop)) != levels(pop))) stop("Provide syntactic R class names for POP.")
            set.seed(as.integer(commandArgs(trailingOnly=TRUE)[1]))
            control <- trainControl(method="cv", number=5, classProbs=TRUE,
                                    savePredictions="final", summaryFunction=multiClassSummary)
            fit <- train(x=tab[-1], y=pop, method="glmnet", metric="logLoss", trControl=control)
            final <- fit$finalModel
            weights <- coef(final, s=final$lambdaOpt)
            matrix <- do.call(rbind, lapply(weights, function(w) as.numeric(w)))
            result <- data.frame(POP=names(weights), matrix)
            names(result) <- c("POP", "intercept", names(tab)[-1])
            options(digits=17)
            write.table(result, "coefficients.tsv", sep="\\t", quote=FALSE, row.names=FALSE)
            best <- data.frame(fit$bestTune, R=as.character(getRversion()),
                               caret=as.character(packageVersion("caret")),
                               glmnet=as.character(packageVersion("glmnet")))
            write.table(best, "fit.tsv", sep="\\t", quote=FALSE, row.names=FALSE)
            """;

    static Path fit(Map<String,String> opts, Path dir, List<GenoPredCli.Row> panel, Map<String,Object> meta,
                    List<String> warnings) throws Exception {
        String executable = FollowupSupport.required(opts, "rscript");
        if (Path.of(executable).getParent() != null)
            executable = Path.of(executable).toAbsolutePath().normalize().toString();
        int seed = AnalysisFileSupport.positive(FollowupSupport.required(opts, "seed"), "seed");
        int timeout = FollowupSupport.integer(opts, "timeout", 1800, 1, 86400);
        Path training = dir.resolve("training.tsv"), script = dir.resolve("fit.R"), log = dir.resolve("fit.log");
        int n = panel.get(0).pc().length;
        try (var writer = Files.newBufferedWriter(training)) {
            writer.write("POP");
            for (int j = 1; j <= n; j++) writer.write("\tPC" + j);
            writer.newLine();
            for (var row : panel) {
                writer.write(row.group());
                for (double score : row.pc()) writer.write("\t" + score);
                writer.newLine();
            }
        }
        Files.writeString(script, SCRIPT);
        int status = AnalysisFileSupport.process(List.of(executable, "--vanilla", "fit.R", Integer.toString(seed)),
                log, dir, timeout);
        if (status == 3) throw new VariantScoreAnalysis.Unavailable(
                "Install caret and glmnet for the selected Rscript or supply --coefficients");
        if (status != 0 || !Files.isRegularFile(dir.resolve("fit.tsv")))
            throw new IOException("Check Rscript, POP labels and fold counts. " + AnalysisFileSupport.diagnostic(log));
        Files.delete(training);
        Files.delete(script);
        if (Files.readString(log).toLowerCase(Locale.ROOT).contains("warning"))
            warnings.add("WARNING. Review R diagnostics in fit.log and package versions in fit.tsv before using the fit.");
        meta.put("folds", 5);
        meta.put("seed", seed);
        return dir.resolve("coefficients.tsv");
    }
}
