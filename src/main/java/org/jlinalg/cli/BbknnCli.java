/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

final class BbknnCli {
    private BbknnCli() {}

    private static final String HELP = """
            bbknn exact --edition 1.4.1|1.5.1 --embedding coordinates.tsv --metadata cells.tsv --out NEW
              [--cell-col cell] [--batch-col batch] [--neighbors-within-batch 3] [--n-pcs 50]
              [--metric euclidean|l2|manhattan|l1|chebyshev|minkowski] [--trim N]
              [--set-op-mix-ratio 1] [--local-connectivity 1] [--write-neighbors true|false]
              Build a batch-balanced graph in Java using exact nearest neighbours. Embedding rows are cells;
              the first column is their unique ID, followed by numeric coordinates. Metadata is joined by ID.
              Output distances.mtx and connectivities.mtx use the row and column order in cells.tsv.
            bbknn original --edition 1.4.1|1.5.1 --python PYTHON --out NEW
              Supply --embedding coordinates.tsv --metadata cells.tsv or --h5ad FILE [--use-rep X_pca].
              [--batch-col batch] [--neighbors-within-batch 3] [--n-pcs 50] [--metric NAME] [--trim N]
              [--approx true|false] [--set-op-mix-ratio 1] [--local-connectivity 1]
              Run the selected original release. Both releases default to Annoy. The default metric is
              angular in 1.4.1 and Euclidean in 1.5.1. Outputs are a directed distance graph and a
              weighted connectivity graph over the original cells. Read docs/bbknn.md for backend options.
              Exit 3 means an input or runtime is unavailable. Exit 2 means an input or analysis failed.
              Open WARNINGS.md in the new output directory for the cause and the required action.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var options = new HashSet<>(switch (op) {
                case "exact" -> BbknnExact.OPTIONS;
                case "original" -> BbknnOriginal.OPTIONS;
                default -> throw new IllegalArgumentException("Choose bbknn exact or bbknn original");
            });
            options.add("out");
            var values = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), options);
            return VariantScoreAnalysis.execute("bbknn", op, values, out, err, (dir, manifest, warnings) -> {
                if (op.equals("exact")) BbknnExact.run(values, dir, manifest, warnings);
                else BbknnOriginal.run(values, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See bbknn --help.");
            return 2;
        }
    }
}
