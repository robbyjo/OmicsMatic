/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class MastCli {
    private MastCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(MastOriginal.HELP);
            out.print(MastSeurat.HELP);
            out.print(MastConcordance.HELP);
            return 0;
        }
        String operation = args[0];
        var accepted = switch (operation) {
            case "fit-original" -> MastOriginal.OPTIONS;
            case "markers-original" -> MastSeurat.OPTIONS;
            case "concordance" -> MastConcordance.OPTIONS;
            default -> null;
        };
        if (accepted == null) {
            err.println("FAIL2. Unknown mast operation " + operation + ". See mast --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), accepted);
            return VariantScoreAnalysis.execute("mast", operation, options, out, err, (dir, manifest, warnings) -> {
                switch (operation) {
                    case "fit-original" -> MastOriginal.run(options, dir, manifest, warnings);
                    case "markers-original" -> MastSeurat.run(options, dir, manifest, warnings);
                    case "concordance" -> MastConcordance.run(options, dir, manifest, warnings);
                    default -> throw new IllegalStateException(operation);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mast --help.");
            return 2;
        }
    }
}
