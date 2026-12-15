/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class CcplotrCli {
    private CcplotrCli() {}
    static final String HELP = """
            ccplotr circos --interactions FILE --expression FILE --out NEW
              Plot directional, scored ligand-receptor interactions with cluster mean expression (option C).
              [--top 15] [--palette BuPu] [--cell-colors FILE] [--scale false] [--legend true] [--cex 1]
              Interaction columns are source, target, ligand, receptor and score.
              Expression columns are cell_type, gene and mean_exp. Cell colors use cell_type and color (#RRGGBB).
            ccplotr prepare --scores FILE --sender CELL --receiver CELL --out NEW [--averages FILE]
              Reshape two directional CellPhoneDB score columns and retain positive scores for complete gene pairs.
              Optional Seurat cluster averages have a gene column and one numeric column per cluster.
            ccplotr original --help
              Run the pinned CCPlotR 0.99.3 package with R.
            Exit 0 completed, 2 failed, 3 skipped. Read WARNINGS.md for the cause and recovery steps.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("original"))
            return CcplotrOriginal.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        try {
            var keys = switch (operation) {
                case "circos" -> CcplotrNative.OPTIONS;
                case "prepare" -> CcplotrPrepare.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown CCPlotR operation " + operation);
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), keys);
            return VariantScoreAnalysis.execute("ccplotr", operation, options, out, err, (dir, manifest, warnings) -> {
                if ("prepare".equals(operation)) CcplotrPrepare.run(options, dir, manifest, warnings);
                else CcplotrNative.run(options, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ccplotr --help.");
            return 2;
        }
    }
}
