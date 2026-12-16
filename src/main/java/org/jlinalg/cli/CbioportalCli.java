/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class CbioportalCli {
    private CbioportalCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(CbioportalRetrieve.HELP);
            out.print(CbioportalClinicalCohort.HELP);
            out.print(CbioportalMutationFrequency.HELP);
            out.print(CbioportalExpressionSurvival.HELP);
            return 0;
        }
        String operation = args[0];
        try {
            var allowed = switch (operation) {
                case "retrieve" -> CbioportalRetrieve.OPTIONS;
                case "clinical-cohort" -> CbioportalClinicalCohort.OPTIONS;
                case "mutation-frequency" -> CbioportalMutationFrequency.OPTIONS;
                case "expression-survival" -> CbioportalExpressionSurvival.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown cBioPortal operation " + operation);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("cbioportal",operation,opts,out,err,(dir,manifest,warnings) -> {
                switch (operation) {
                    case "retrieve" -> CbioportalRetrieve.run(opts,dir,manifest,warnings);
                    case "clinical-cohort" -> CbioportalClinicalCohort.run(opts,dir,manifest,warnings);
                    case "mutation-frequency" -> CbioportalMutationFrequency.run(opts,dir,manifest,warnings);
                    case "expression-survival" -> CbioportalExpressionSurvival.run(opts,dir,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See cbioportal --help.");
            return 2;
        }
    }
}
