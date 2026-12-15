/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;

/** Standalone gene network inference with Arboreto's GRNBoost2. */
final class GrnBoost2Cli {
    private GrnBoost2Cli() {}

    private static final Set<String> OPTIONS = Set.of("expression", "matrix-genes", "tf-names",
            "cell-id-column", "seed", "limit", "early-stop-window", "workers", "python", "timeout", "out");
    private static final String HELP = """
            grnboost2 infer --expression MATRIX --out NEW [--tf-names FILE] [--seed UINT32]
              [--cell-id-column FIRST_COLUMN | --matrix-genes FILE]
              [--limit TOP_EDGES] [--early-stop-window N] [--workers N]
              [--python EXECUTABLE] [--timeout SECONDS]

            Supply a cells-by-genes TSV, optionally gzipped. Name the leading cell ID column if present.
            For a genes-by-cells Matrix Market file, supply an ordered gene-name file with --matrix-genes.
            --tf-names accepts one regulator name per line. Omit it to use every gene as a candidate regulator.
            Each output row gives a TF, target and positive importance, ordered by decreasing importance.
            Install Arboreto and compatible scientific packages into the Python selected by --python.
            A skipped run returns exit code 3. Read WARNINGS.md for the missing prerequisite and retry.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help")
                || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("infer")) throw new IllegalArgumentException("Expected the infer operation");
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("GRNBoost2", "infer", options, out, err, (dir, manifest, warnings) ->
                    GrnBoost2Original.run(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See grnboost2 --help.");
            return 2;
        }
    }
}
