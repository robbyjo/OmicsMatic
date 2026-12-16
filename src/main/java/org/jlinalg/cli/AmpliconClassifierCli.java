/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class AmpliconClassifierCli {
    private AmpliconClassifierCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(AmpliconSimilarity.HELP);
            out.print(AmpliconComplexity.HELP);
            out.print(AmpliconClassifierOriginal.HELP);
            out.print(AmpliconClassifierOriginal.CLASSIFY_HELP);
            out.print(AmpliconClassifierStudy.HELP);
            return 0;
        }
        String operation = args[0];
        try {
            String[] rest = Arrays.copyOfRange(args, 1, args.length);
            if (operation.equals("similarity")) return AmpliconSimilarity.run(rest, out, err);
            var allowed = switch (operation) {
                case "complexity" -> AmpliconComplexity.OPTIONS;
                case "similarity-original" -> AmpliconClassifierOriginal.OPTIONS;
                case "classify-original" -> AmpliconClassifierOriginal.CLASSIFY_OPTIONS;
                case "junction-enrichment" -> AmpliconClassifierStudy.JUNCTION_OPTIONS;
                case "longitudinal" -> AmpliconClassifierStudy.LONGITUDINAL_OPTIONS;
                default -> throw new IllegalArgumentException("Unknown AmpliconClassifier operation " + operation);
            };
            var options = FollowupSupport.options(rest, allowed);
            return VariantScoreAnalysis.execute("ampliconclassifier", operation, options, out, err, (dir, manifest, warnings) -> {
                switch (operation) {
                    case "complexity" -> AmpliconComplexity.run(options, dir, manifest, warnings);
                    case "similarity-original" -> AmpliconClassifierOriginal.run(options, dir, manifest, warnings);
                    case "classify-original" -> AmpliconClassifierOriginal.classify(options, dir, manifest, warnings);
                    case "junction-enrichment" -> AmpliconClassifierStudy.junctions(options, dir, manifest, warnings);
                    case "longitudinal" -> AmpliconClassifierStudy.longitudinal(options, dir, manifest, warnings);
                    default -> throw new IllegalStateException(operation);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ampliconclassifier --help.");
            return 2;
        }
    }
}
