/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

final class HarmonyPytorchCli {
    private HarmonyPytorchCli() {}

    private static final String HELP = """
            harmony-pytorch integrate --embedding pcs.tsv --metadata cells.tsv --batch-cols donor --out NEW
            harmony-pytorch original --embedding pcs.tsv --metadata cells.tsv --batch-cols donor --out NEW
            harmony-pytorch original --h5ad cells.h5ad --use-rep X_pca --batch-cols donor --out NEW
            harmony-pytorch popv-vote --neighbors neighbors.tsv --reference labels.tsv --levels levels.tsv --out NEW
            Integrate corrects a cells-by-PC matrix in Java. Original invokes the selected PyTorch package.
            Use --edition 0.1.7 (the study edition) or 0.1.8. For multiple batch columns use --batch-cols donor,lab.
            The first coordinate column is cell. Metadata are matched by cell ID (--cell-col cell by default).
            Both engines write corrected.tsv with the original cell order. Native integration also writes objectives.tsv.
            Model options include --n-clusters K, --theta 2, --sigma 0.1, --ridge-lambda 1,
            --block-proportion 0.05, --tau 0, --random-state 0, --max-iter-harmony 10,
            --max-iter-clustering 200, --tol-harmony 0.0001, --tol-clustering 0.00001,
            and --correction-method fast|original. Native: --kmeans-profile legacy|weighted.
            Original: --python EXECUTABLE, --n-jobs N, --use-gpu true|false.
            Original also accepts --reference labels.tsv --levels levels.tsv for the P093 CPU classifier,
            with --weights uniform|distance and --n-neighbors N for its neighbor search.
            popv-vote applies the study classifier to supplied neighbors using the training category order.
            Use --probability-neighbors FILE to compute confidence on a separate graph with the same query IDs.
            Each graph uses cell, reference_cell and distance columns. Class votes use the nearest five neighbors.
            See docs/harmony-pytorch.md for table formats, study scope, and reference runtime instructions.
            Exit 3 indicates missing prerequisites. Exit 2 indicates an input or analysis failure.
            Read WARNINGS.md in the output directory for the cause and required action.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String operation = args[0];
            var keys = new HashSet<>(switch (operation) {
                case "integrate" -> HarmonyPytorchIntegration.OPTIONS;
                case "original" -> HarmonyPytorchOriginal.OPTIONS;
                case "popv-vote" -> Set.of("neighbors", "probability-neighbors", "reference", "levels", "weights");
                default -> throw new IllegalArgumentException("Unknown harmony-pytorch operation " + operation);
            });
            keys.add("out");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), keys);
            return VariantScoreAnalysis.execute("harmony-pytorch", operation, options, out, err, (dir, manifest, warnings) -> {
                switch (operation) {
                    case "integrate" -> HarmonyPytorchIntegration.run(options,dir,manifest,warnings);
                    case "original" -> HarmonyPytorchOriginal.run(options,dir,manifest,warnings);
                    case "popv-vote" -> HarmonyPytorchPopv.run(options,dir,manifest);
                    default -> throw new IllegalStateException(operation);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See harmony-pytorch --help.");
            return 2;
        }
    }
}
