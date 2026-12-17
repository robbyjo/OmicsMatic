/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class ImarisCli {
    private ImarisCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(ImarisConvert.HELP);
            out.print(ImarisImageExport.HELP);
            out.print(ImarisNearestSpots.HELP);
            out.print(ImarisDistanceSummary.HELP);
            return 0;
        }
        String operation = args[0];
        try {
            var allowed = switch (operation) {
                case "convert" -> ImarisConvert.OPTIONS;
                case "export-image" -> ImarisImageExport.OPTIONS;
                case "nearest-spots" -> ImarisNearestSpots.OPTIONS;
                case "summarize-distances" -> ImarisDistanceSummary.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown Imaris operation " + operation);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("imaris",operation,opts,out,err,(dir,manifest,warnings) -> {
                switch (operation) {
                    case "convert" -> ImarisConvert.run(opts,dir,manifest,warnings);
                    case "export-image" -> ImarisImageExport.run(opts,dir,manifest,warnings);
                    case "nearest-spots" -> ImarisNearestSpots.run(opts,dir,manifest,warnings);
                    case "summarize-distances" -> ImarisDistanceSummary.run(opts,dir,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See imaris --help.");
            return 2;
        }
    }
}
