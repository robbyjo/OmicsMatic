/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class RStatsCli {
    private RStatsCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(RStatsLovo.HELP);
            out.print(RStatsOriginal.HELP);
            out.print(RStatsNative.HELP);
            out.print(RStatsGroupAnova.HELP);
            out.print(RStatsGroupEffects.HELP);
            out.print(RStatsEnrichment.HELP);
            out.print(RStatsExplore.HELP);
            out.print(RStatsCorrelation.HELP);
            out.print(RStatsProportion.HELP);
            out.print(RStatsFactor.HELP);
            return 0;
        }
        String operation = args[0];
        var accepted = switch (operation) {
            case "lovo" -> RStatsLovo.OPTIONS;
            case "regression-original","fisher-original","contingency-original","ivw-original" -> RStatsOriginal.OPTIONS;
            case "cor" -> RStatsCorrelation.OPTIONS;
            case "prop-test" -> RStatsProportion.OPTIONS;
            case "factor" -> RStatsFactor.OPTIONS;
            case "pool-folds" -> RStatsNative.OPTIONS;
            case "group-anova" -> RStatsGroupAnova.OPTIONS;
            case "group-summary" -> RStatsGroupEffects.OPTIONS;
            case "enrich" -> RStatsEnrichment.ENRICH;
            case "p-adjust" -> RStatsEnrichment.ADJUST;
            default -> RStatsExplore.options(operation);
        };
        if (accepted == null) {
            err.println("FAIL2. Unknown r-stats operation " + operation + ". See r-stats --help.");
            return 2;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),accepted);
            return VariantScoreAnalysis.execute("r-stats",operation,opts,out,err,(dir,manifest,warnings) -> {
                switch (operation) {
                    case "lovo" -> RStatsLovo.run(opts,dir,manifest,warnings);
                    case "regression-original","fisher-original","contingency-original","ivw-original" ->
                            RStatsOriginal.run(operation,opts,dir,manifest,warnings);
                    case "cor" -> RStatsCorrelation.run(opts,dir,manifest,warnings);
                    case "prop-test" -> RStatsProportion.run(opts,dir,manifest,warnings);
                    case "factor" -> RStatsFactor.run(opts,dir,manifest,warnings);
                    case "pool-folds" -> RStatsNative.run(opts,dir,manifest,warnings);
                    case "group-anova" -> RStatsGroupAnova.run(opts,dir,manifest,warnings);
                    case "group-summary" -> RStatsGroupEffects.run(opts,dir,manifest,warnings);
                    case "enrich","p-adjust" -> RStatsEnrichment.run(operation,opts,dir,manifest,warnings);
                    default -> RStatsExplore.run(operation,opts,dir,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See r-stats --help.");
            return 2;
        }
    }
}
