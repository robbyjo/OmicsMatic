/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

final class ShortreadCli {
    private ShortreadCli() {}

    private static final String HELP = """
            shortread qa --input reads.fastq[.gz] --out NEW
              [--sample-name NAME] [--quality-type auto|phred|solexa]
              Summarize one complete FASTQ in Java.
            shortread original --input reads.fastq[.gz] --out NEW
              [--mode sampled|full] [--sample-size N] [--seed N]
              [--rscript EXE] [--r-library DIR] [--timeout-seconds N]
              Run Bioconductor ShortRead. Its default sample contains up to 1,000,000 reads.
              Retains the QA object, component tables and upstream HTML report.
            Either operation accepts --kallisto-run-info FILE from the matching single-end sample.
              Adds pseudoaligned reads and their fraction to a separate sample summary.
              Exit 3 means a prerequisite is unavailable. Exit 2 means the analysis failed.
              See WARNINGS.md and, for an R process, original.log in the new output directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        try {
            boolean original = operation.equals("original");
            var allowed = new HashSet<>(original ? ShortreadOriginal.OPTIONS : ShortreadNative.options(operation));
            allowed.add("out");
            allowed.add("kallisto-run-info");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("shortread", operation, options, out, err, (dir, manifest, warnings) -> {
                if (original) ShortreadOriginal.run(options, dir, manifest, warnings);
                else ShortreadNative.run(operation, options, dir, manifest, warnings);
                if (options.containsKey("kallisto-run-info"))
                    ShortreadKallisto.summarize(options.get("kallisto-run-info"),
                            original ? dir.resolve("results/read-counts.tsv") : dir.resolve("read-counts.tsv"),
                            dir, manifest);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See shortread --help.");
            return 2;
        }
    }
}
