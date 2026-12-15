/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

final class DecouplerCli {
    private DecouplerCli() {}

    private static final String HELP = """
            decoupler pseudobulk --edition 1.4.0|1.5.0 --metadata cells.tsv --sample-col sample --out NEW
              Supply --counts cells-by-genes.tsv or --mtx genes-by-cells.mtx --features features.tsv --barcodes barcodes.tsv.
              Plain and .gz inputs are accepted. Counts TSV has a header and cell IDs in the first column.
              Features and barcodes have no header. The first feature column supplies unique gene IDs.
              [--cell-col cell] [--group-col cell_type | --group-cols column1,column2]
              [--min-cells 10] [--min-counts 1000] [--min-prop N --min-samples N]
              [--dtype float32|float64] [--skip-checks true|false]
              Sum counts per sample and optional group. Write counts.tsv, proportions.tsv, profiles.tsv,
              metadata.tsv and membership.tsv. Proportions are fractions of input cells with a nonzero value.
            decoupler ulm|mlm --matrix observations.tsv --network edges.tsv --python PYTHON --out NEW
              Run upstream decoupler 1.5.0 using a matrix with observation IDs followed by target columns.
              [--source-col source] [--target-col target] [--weight-col weight] [--min-n 5]
              [--batch-size 10000] [--timeout-seconds 900]
              Exit 3 indicates an unavailable input or runtime. Exit 2 indicates invalid inputs or failed execution.
              Read WARNINGS.md in the output directory for the cause and the required action.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        try {
            Set<String> allowed = switch (operation) {
                case "pseudobulk" -> DecouplerCounts.OPTIONS;
                case "ulm", "mlm" -> DecouplerActivity.OPTIONS;
                default -> throw new IllegalArgumentException("Choose pseudobulk, ulm or mlm");
            };
            var options = new HashSet<>(allowed);
            options.add("out");
            var values = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), options);
            return VariantScoreAnalysis.execute("decoupler", operation, values, out, err, (dir, manifest, warnings) -> {
                if (operation.equals("pseudobulk")) DecouplerCounts.run(values, dir, manifest, warnings);
                else DecouplerActivity.run(operation, values, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See decoupler --help.");
            return 2;
        }
    }
}
