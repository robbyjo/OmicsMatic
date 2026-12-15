/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class MatlabCli {
    private MatlabCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(MatlabBootci.HELP);
            out.print(MatlabNonlinearFit.HELP);
            out.print(MatlabNonlinearIntervals.HELP);
            return 0;
        }
        String operation = args[0];
        try {
            var allowed = switch (operation) {
                case "bootci" -> MatlabBootci.OPTIONS;
                case "fitnlm" -> MatlabNonlinearFit.OPTIONS;
                case "coefci" -> MatlabNonlinearIntervals.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown MATLAB operation " + operation);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("matlab",operation,opts,out,err,(dir,manifest,warnings) -> {
                switch (operation) {
                    case "bootci" -> MatlabBootci.run(opts,dir,manifest,warnings);
                    case "fitnlm" -> MatlabNonlinearFit.run(opts,dir,manifest,warnings);
                    case "coefci" -> MatlabNonlinearIntervals.run(opts,dir,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See matlab --help.");
            return 2;
        }
    }
}
