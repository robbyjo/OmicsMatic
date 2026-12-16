/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class PopLdDecayCli {
    private PopLdDecayCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("""
                    poplddecay stats                Calculate LD by physical distance from a VCF.
                    poplddecay plot                 Plot single- or multi-population LD decay in Java.
                    poplddecay stats-original       Calculate LD with an original PopLDdecay executable.
                    poplddecay plot-one-original    Run the original one-population Perl/R plotter.
                    poplddecay plot-multi-original  Run the original multi-population Perl/R plotter.
                    Add --help after an operation for inputs, output files, and prerequisites.
                    """);
            return 0;
        }
        return switch (args[0]) {
            case "stats" -> PopLdDecayStats.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            case "plot" -> PopLdDecayPlot.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            case "stats-original", "plot-one-original", "plot-multi-original" -> PopLdDecayOriginal.run(args, out, err);
            default -> {
                err.println("FAIL2. Unknown PopLDdecay operation. See poplddecay --help.");
                yield 2;
            }
        };
    }
}
