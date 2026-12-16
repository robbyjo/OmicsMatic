/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class PhmCli {
    private PhmCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(PhmGwas.HELP);
            out.print(PhmExpression.HELP);
            out.print(PhmLdScores.HELP);
            out.print(PhmAssociations.HELP);
            out.print(PhmNative.HELP);
            out.print(PhmOriginal.HELP);
            out.print(PhmSummary.HELP);
            return 0;
        }
        String operation = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        try {
            if (operation.equals("fit")) return PhmNative.run(rest, out, err);
            var allowed = switch (operation) {
                case "prepare-gwas" -> PhmGwas.OPTIONS;
                case "prepare-expression" -> PhmExpression.OPTIONS;
                case "ld-scores" -> PhmLdScores.OPTIONS;
                case "prepare-associations" -> PhmAssociations.OPTIONS;
                case "enrich-original" -> PhmOriginal.OPTIONS;
                case "summarize" -> PhmSummary.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown PHM operation " + operation);
            };
            var options = FollowupSupport.options(rest, allowed);
            return VariantScoreAnalysis.execute("phm", operation, options, out, err, (dir, manifest, warnings) -> {
                switch (operation) {
                    case "prepare-gwas" -> PhmGwas.run(options, dir, manifest, warnings);
                    case "prepare-expression" -> PhmExpression.run(options, dir, manifest, warnings);
                    case "ld-scores" -> PhmLdScores.run(options, dir, manifest, warnings);
                    case "prepare-associations" -> PhmAssociations.run(options, dir, manifest, warnings);
                    case "enrich-original" -> PhmOriginal.run(options, dir, manifest, warnings);
                    case "summarize" -> PhmSummary.run(options, dir, manifest, warnings);
                    default -> throw new IllegalStateException(operation);
                }
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See phm --help.");
            return 2;
        }
    }
}
