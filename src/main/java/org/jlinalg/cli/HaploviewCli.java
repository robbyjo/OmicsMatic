/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class HaploviewCli {
    private HaploviewCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("""
                    haploview pairs          Estimate pairwise linkage disequilibrium from genotypes in Java.
                    haploview plot           Draw an LD map from Haploview pair estimates and ordered markers.
                    haploview call-original  Run the original Haploview program on genotype data.
                    Add --help after an operation for its options and outputs.
                    """);
            return 0;
        }
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "pairs" -> HaploviewPairs.run(rest, out, err);
            case "plot" -> HaploviewPlot.run(rest, out, err);
            case "call-original" -> HaploviewOriginal.run(rest, out, err);
            default -> {
                err.println("FAIL2. Unknown operation. See haploview --help.");
                yield 2;
            }
        };
    }
}
