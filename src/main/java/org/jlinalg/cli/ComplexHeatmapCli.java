/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class ComplexHeatmapCli {
    private ComplexHeatmapCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if(args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(ComplexHeatmapCorrelations.HELP);out.print(ComplexHeatmapCells.HELP);out.print(ComplexHeatmapPseudotime.HELP);
            out.print(ComplexHeatmapNative.HELP);out.print(ComplexHeatmapOriginal.HELP);
            return 0;
        }
        String op=args[0];
        var rest=Arrays.copyOfRange(args,1,args.length);
        try {
            if(op.equals("draw")) return ComplexHeatmapNative.run(rest,out,err);
            var keys=switch(op) {
                case "prepare-correlations" -> ComplexHeatmapCorrelations.OPTIONS;
                case "prepare-celltypes" -> ComplexHeatmapCells.OPTIONS;
                case "prepare-pseudotime" -> ComplexHeatmapPseudotime.OPTIONS;
                case "render-original" -> ComplexHeatmapOriginal.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown operation "+op);
            };
            var opts=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("complexheatmap",op,opts,out,err,(dir,manifest,warnings)-> {
                switch(op) {
                    case "prepare-correlations" -> ComplexHeatmapCorrelations.run(opts,dir,manifest,warnings);
                    case "prepare-celltypes" -> ComplexHeatmapCells.run(opts,dir,manifest,warnings);
                    case "prepare-pseudotime" -> ComplexHeatmapPseudotime.run(opts,dir,manifest,warnings);
                    case "render-original" -> ComplexHeatmapOriginal.run(opts,dir,manifest,warnings);
                    default -> throw new IllegalStateException(op);
                }
            });
        } catch(IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See complexheatmap --help.");
            return 2;
        }
    }
}
