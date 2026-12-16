/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class PeacokCli {
    private PeacokCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(PeacokCodes.HELP);
            out.print(PeacokAssociation.HELP);
            out.print(PeacokOriginal.HELP);
            out.print(PeacokOriginal.PARSE_HELP);
            out.print(PeacokStudy.HELP);
            return 0;
        }
        String operation = args[0];
        try {
            if (operation.equals("quantitative") || operation.equals("fisher")) {
                return PeacokAssociation.run(args, out, err);
            }
            var allowed = switch (operation) {
                case "annotate-codes" -> PeacokCodes.OPTIONS;
                case "associate-original" -> PeacokOriginal.OPTIONS;
                case "parse-original" -> PeacokOriginal.PARSE_OPTIONS;
                case "phenotype-index" -> PeacokStudy.PHENOTYPE_OPTIONS;
                case "select-burdens" -> PeacokStudy.BURDEN_OPTIONS;
                default -> throw new IllegalArgumentException("Unknown PEACOK operation " + operation);
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("peacok", operation, options, out, err, (dir, manifest, warnings) -> {
                switch (operation) {
                    case "annotate-codes" -> PeacokCodes.run(options, dir, manifest, warnings);
                    case "associate-original" -> PeacokOriginal.run(options, dir, manifest, warnings);
                    case "parse-original" -> PeacokOriginal.parse(options, dir, manifest, warnings);
                    case "phenotype-index" -> PeacokStudy.phenotypes(options, dir, manifest, warnings);
                    case "select-burdens" -> PeacokStudy.burdens(options, dir, manifest, warnings);
                    default -> throw new IllegalStateException(operation);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See peacok --help.");
            return 2;
        }
    }
}
