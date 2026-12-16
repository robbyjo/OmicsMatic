/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class VistosegCli {
    private VistosegCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(VistosegSegment.HELP);
            out.print(VistosegRefine.HELP);
            out.print(VistosegCount.HELP);
            return 0;
        }
        String operation = args[0];
        try {
            var allowed = switch (operation) {
                case "segment" -> VistosegSegment.OPTIONS;
                case "refine" -> VistosegRefine.OPTIONS;
                case "count" -> VistosegCount.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown VistoSeg operation " + operation);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("vistoseg",operation,opts,out,err,(dir,manifest,warnings) -> {
                switch (operation) {
                    case "segment" -> VistosegSegment.run(opts,dir,manifest,warnings);
                    case "refine" -> VistosegRefine.run(opts,dir,manifest,warnings);
                    case "count" -> VistosegCount.run(opts,dir,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See vistoseg --help.");
            return 2;
        }
    }
}
