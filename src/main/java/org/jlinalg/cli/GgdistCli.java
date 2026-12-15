/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class GgdistCli {
    private GgdistCli() {}
    static final String HELP = """
            ggdist pointinterval|slabinterval|eye --input FILE --out NEW [--value COLUMN] [--group COLUMN]
              Compute a median with central quantile intervals, histogram slab, or bounded density eye.
              --widths 0.66,0.95  --scale identity|log10  --lower N  --upper N
              --bin-width N (histogram)  --orientation horizontal|vertical  --side top|both  --label TEXT
              Clipping precedes --limit-lower/--limit-upper censoring and transformation. Intervals use the plotting scale.
            ggdist dots --help
              Lay out sample dots using the swarm geometry.
            ggdist study-values --manifest FILE --metric METRIC --out NEW [--include-promoters true]
              Read per-biosample P153 prediction tables. Manifest columns: dataset, biosample, model, file.
              Metrics: dist_to_tss, log10_dist_to_tss, enh_region_size, num_enh_per_gene, num_gene_per_enh.
            ggdist original --help
              Run ggdist 3.3.3 in R from a configured library.
            Exit 0 completed, 2 failed, 3 skipped. Read WARNINGS.md when present.
            """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length > 0 && args[0].equals("original"))
            return GgdistOriginal.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length > 0 && args[0].equals("dots") && Arrays.asList(args).contains("--help")) {
            out.print(GgdistDots.HELP);
            return 0;
        }
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        try {
            var keys = switch (op) {
                case "pointinterval","slabinterval","eye" -> GgdistNative.OPTIONS;
                case "dots" -> GgdistDots.OPTIONS;
                case "study-values" -> GgdistStudyValues.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown ggdist operation " + op);
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("ggdist",op,options,out,err,(dir,m,warnings) -> {
                switch (op) {
                    case "dots" -> GgdistDots.run(options,dir,m,warnings);
                    case "study-values" -> GgdistStudyValues.run(options,dir,m,warnings);
                    default -> GgdistNative.run(op,options,dir,m,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ggdist --help.");
            return 2;
        }
    }
}
