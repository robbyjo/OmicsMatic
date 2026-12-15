/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

final class GeneOverlapCli {
    private GeneOverlapCli() {}
    private static final String HELP = """
            geneoverlap pair --sets-a A.tsv --sets-b B.tsv --genome-size N --out NEW
            geneoverlap matrix --sets-a A.tsv [--sets-b B.tsv] [--adjust BH] --universe genes.tsv --out NEW
            geneoverlap original --mode matrix|pair --sets-a A.tsv [--sets-b B.tsv] [--edition 1.34.0] --out NEW
            Set tables have set and gene columns. Mark missing identifiers with an optional missing column.
            Use --genome-size N, --universe FILE (gene column), or --spec mm9.gene|hg19.gene|rn4.gene.
            The default background is the original package's mouse preset, 23,000.
            Pair mode compares one set on each axis. Matrix mode uses self comparisons when B is omitted.
            All modes write overlaps.tsv and intersections.tsv. Matrices also include five wide statistics tables.
            Use --adjust none|holm|hochberg|hommel|bonferroni|BH|BY|fdr for adjusted matrix P values.
            Use original with --heatmap odds.ratio|Jaccard for the upstream PDF and --rscript or --library to select R.
            Missing prerequisites return exit 3. Invalid analyses return exit 2. See WARNINGS.md in the output.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String operation = args[0];
            var allowed = new HashSet<>(switch (operation) {
                case "pair" -> Set.of("sets-a","sets-b","spec","genome-size");
                case "matrix" -> Set.of("sets-a","sets-b","spec","genome-size","adjust");
                case "original" -> GeneOverlapOriginal.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown geneoverlap operation " + operation);
            });
            allowed.addAll(List.of("universe","out"));
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("geneoverlap", operation, options, out, err, (dir, manifest, warnings) -> {
                var resolved = GeneOverlapInputs.resolveUniverse(options,manifest);
                if (operation.equals("original")) GeneOverlapOriginal.run(resolved,dir,manifest,warnings);
                else GeneOverlapMatrix.run(operation,resolved,dir,manifest,warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See geneoverlap --help.");
            return 2;
        }
    }
}
