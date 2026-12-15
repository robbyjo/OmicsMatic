/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

final class MilopyCli {
    private MilopyCli() {}
    private static final String HELP = """
            milopy neighborhoods --edition VERSION --cells cells.tsv --embedding coordinates.tsv
              --connectivities graph.mtx --distances distances.mtx --out NEW
              [--prop 0.1] [--seed 42] [--precision float32|float64]
              Sample and refine neighbourhoods on the supplied graph. The embedding starts with cell.
            milopy counts --edition VERSION --membership membership.mtx --cells cells.tsv
              --neighborhoods neighborhoods.tsv --metadata cells-with-samples.tsv --out NEW
              [--cell-col cell] [--sample-col sample] [--sample-levels levels.tsv]
              Sample counts on a cell-by-neighbourhood matrix. The axes use cell and index_cell.
            milopy annotate --edition VERSION --membership membership.mtx --cells cells.tsv
              --neighborhoods neighborhoods.tsv --metadata annotations.tsv --annotation-col celltype --out NEW
              [--cell-col cell] [--annotation-levels levels.tsv] [--min-fraction 0.6] [--scipy-version 1.8.1|1.10.1|1.11.4]
              [--membership-dtype integer|float32|float64]
              Assign majority labels and report the proportion of each labelled cell type per neighbourhood.
            milopy spatial-fdr --edition VERSION --table results.tsv --out NEW
              [--id-col index_cell] [--p-col PValue] [--distance-col kth_distance]
              Apply the revision's kth-distance-weighted FDR to supplied neighbourhood P-values.
            milopy original --edition VERSION --h5ad study.h5ad --stage neighborhoods|counts|da --out NEW
              [--python PYTHON] [--neighbors-key KEY] [--prop 0.1] [--seed 42]
              Supply --sample-col KEY for counts or DA. Supply --design '~ condition' for DA.
              Select milopy 0.0.999 or 0.1.1. See docs/milopy.md for input schemas and tested runtimes.
              Exit 3 identifies missing prerequisites. Exit 2 identifies invalid input or a failed analysis.
              Read WARNINGS.md in the output directory for the cause and action.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var options = new HashSet<>(switch (op) {
                case "neighborhoods" -> MilopyNeighborhoods.OPTIONS;
                case "counts" -> MilopyNative.COUNTS;
                case "annotate" -> MilopyNative.ANNOTATE;
                case "spatial-fdr" -> MilopyNative.FDR;
                case "original" -> MilopyOriginal.OPTIONS;
                default -> throw new IllegalArgumentException("Choose milopy neighborhoods, counts, annotate, spatial-fdr or original");
            });
            options.add("out");
            var values = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), options);
            return VariantScoreAnalysis.execute("milopy", op, values, out, err, (dir, manifest, warnings) -> {
                switch (op) {
                    case "neighborhoods" -> MilopyNeighborhoods.run(values, dir, manifest, warnings);
                    case "counts" -> MilopyNative.counts(values, dir, manifest, warnings);
                    case "annotate" -> MilopyNative.annotate(values, dir, manifest, warnings);
                    case "spatial-fdr" -> MilopyNative.fdr(values, dir, manifest, warnings);
                    case "original" -> MilopyOriginal.run(values, dir, manifest, warnings);
                    default -> throw new IllegalStateException(op);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See milopy --help.");
            return 2;
        }
    }
}
