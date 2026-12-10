/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class ScDistCli {
    private ScDistCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("""
                    Compare single-cell expression states across conditions with scDist 1.1.5
                      scdist fit-original --help      Fit scDist to normalized expression using the original R package
                      scdist summarize-pcs --help     Calculate distances and tests from fitted PC effects in Java
                      scdist dist-genes --help        Rank signed gene effects and reproduce the original plot labels
                      scdist compare-original --help  Compare within-type condition distances with between-type distances
                    """.stripTrailing());
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "fit-original" -> ScDistOriginal.run(tail, out, err);
            case "summarize-pcs" -> ScDistNativeCli.run(tail, out, err);
            case "dist-genes" -> ScDistGenesCli.run(tail, out, err);
            case "compare-original" -> ScDistOriginal.runComparison(tail, out, err);
            default -> {
                err.println("FAIL2. Unknown scDist command '" + args[0] + "'. Use scdist --help.");
                yield 2;
            }
        };
    }
}
