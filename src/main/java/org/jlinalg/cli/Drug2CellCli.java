/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

final class Drug2CellCli {
    private Drug2CellCli() {}
    private static final String HELP = """
            drug2cell score --expression cells.tsv --sets sets.tsv --out NEW
            drug2cell score --h5ad cells.h5ad --sets sets.tsv [--layer NAME | --use-raw true] --out NEW
            drug2cell original --h5ad cells.h5ad [--sets sets.tsv] [--python EXECUTABLE] --out NEW
            Score evaluates gene sets in Java. Original uses a selected Drug2Cell installation.
            Expression TSV starts with cell, then one column per gene. Targets have set and gene columns.
            An optional category column supports --categories A,B. Native targets: --sets or DRUG2CELL_TARGETS.
            The original runtime can read its bundled targets. Use --export-sets true to export memberships.
            Use --method mean (default) or seurat. Seurat options: --n-bins 25 --ctrl-size 50 --seed INTEGER.
            Native TSV uses float64 by default; --dtype float32 selects single-precision input. H5AD keeps its dtype.
            Both commands write scores.tsv (cells by set) and targets.tsv (matched genes).
            Exit 3 indicates a missing input or runtime. Exit 2 reports a failed analysis.
            Open WARNINGS.md in the result directory for the cause and required action.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String operation = args[0];
            var keys = new HashSet<>(switch (operation) {
                case "score" -> Drug2CellScore.OPTIONS;
                case "original" -> Drug2CellOriginal.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown drug2cell operation " + operation);
            });
            keys.add("out");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), keys);
            return VariantScoreAnalysis.execute("drug2cell", operation, options, out, err, (dir, manifest, warnings) -> {
                if (operation.equals("score")) Drug2CellScore.run(options, dir, manifest, warnings);
                else Drug2CellOriginal.run(options, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See drug2cell --help.");
            return 2;
        }
    }
}
