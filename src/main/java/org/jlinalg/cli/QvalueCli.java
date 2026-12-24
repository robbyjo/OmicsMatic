/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;

final class QvalueCli {
    private static final Set<String> NATIVE = Set.of("estimate", "pi0", "lfdr", "truncp");
    private static final Set<String> ORIGINAL = Set.of("estimate-original", "pi0-original", "lfdr-original",
            "truncp-original", "empirical-original");

    private QvalueCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(QvalueNative.HELP);
            out.print(QvalueGrouped.HELP);
            out.print(QvalueEmpirical.HELP);
            out.print(QvalueGeneInteractions.HELP);
            out.print(QvalueOriginal.HELP);
            return 0;
        }
        String operation = args[0];
        if (operation.equals("grouped")) return QvalueGrouped.run(args, out, err);
        if (NATIVE.contains(operation)) return QvalueNative.run(args, out, err);
        boolean empirical = operation.equals("empirical");
        boolean interactions = operation.equals("gene-interactions");
        if (!empirical && !interactions && !ORIGINAL.contains(operation)) {
            err.println("FAIL2. Unknown qvalue operation " + operation + ". See qvalue --help.");
            return 2;
        }
        try {
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    empirical ? QvalueEmpirical.OPTIONS : interactions ? QvalueGeneInteractions.OPTIONS : QvalueOriginal.OPTIONS);
            return VariantScoreAnalysis.execute("qvalue", operation, options, out, err, (dir, manifest, warnings) -> {
                if (empirical) QvalueEmpirical.run(options, dir, manifest, warnings);
                else if (interactions) QvalueGeneInteractions.run(options, dir, manifest, warnings);
                else QvalueOriginal.run(operation, options, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See qvalue --help.");
            return 2;
        }
    }
}
