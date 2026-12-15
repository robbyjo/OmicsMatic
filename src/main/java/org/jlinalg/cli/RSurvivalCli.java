/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class RSurvivalCli {
    private static final Set<String> ORIGINAL = Set.of("coxph-original","survfit-original","survdiff-original","km-plot-original");
    private RSurvivalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(RSurvivalNative.HELP);
            out.print(RSurvivalPairwise.HELP);
            out.print(RSurvivalCutpoint.HELP);
            out.print(RSurvivalOriginal.HELP);
            return 0;
        }
        String operation=args[0];
        if (operation.equals("km") || operation.equals("logrank") || operation.equals("cox"))
            return RSurvivalNative.run(args,out,err);
        try {
            var allowed = switch(operation) {
                case "pairwise-logrank" -> RSurvivalPairwise.OPTIONS;
                case "cutpoint" -> RSurvivalCutpoint.OPTIONS;
                default -> {
                    if (!ORIGINAL.contains(operation)) throw new IllegalArgumentException("Unknown r-survival operation "+operation);
                    yield RSurvivalOriginal.OPTIONS;
                }
            };
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("r-survival",operation,options,out,err,(dir,manifest,warnings) -> {
                switch(operation) {
                    case "pairwise-logrank" -> RSurvivalPairwise.run(options,dir,manifest,warnings);
                    case "cutpoint" -> RSurvivalCutpoint.run(options,dir,manifest,warnings);
                    default -> RSurvivalOriginal.run(operation,options,dir,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See r-survival --help.");
            return 2;
        }
    }
}
