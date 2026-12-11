/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

/** Marker selection and published marker results for single-cell expression clusters. */
final class NSForestCli {
    private NSForestCli() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                .toArray(String[]::new);
        if (args.length == 0 || args[0].equals("help") || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("NS-Forest selects small combinations of markers for labeled cell clusters.");
            out.println("  nsforest original --help   Run the original random-forest marker workflow on AnnData.");
            out.println("  nsforest select --help     Select markers from expression data and ranked forest candidates.");
            out.println("  nsforest score --help      Score a supplied marker panel for each labeled cluster.");
            out.println("  nsforest study --help      Read and compare published temporal cortex marker tables.");
            return 0;
        }
        return switch (args[0]) {
            case "original" -> NSForestUpstream.run(args, out, err);
            case "select", "score" -> NSForestNative.run(args, out, err);
            case "study" -> NSForestStudy.run(args, out, err);
            default -> {
                err.println("FAIL2. Unknown NS-Forest operation. Run nsforest --help for available commands.");
                yield 2;
            }
        };
    }
}
