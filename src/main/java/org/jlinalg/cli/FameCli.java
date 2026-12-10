/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class FameCli {
    private FameCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("FAst Marginal Epistasis testing for quantitative traits");
            out.println("  fame annotations --help   Build the BIM-ordered, one-bin-per-variant matrix");
            out.println("  fame fit --help           Native Java FAME");
            out.println("  fame fit-original --help  Upstream FAME executable");
            return 0;
        }
        String[] flags = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "annotations" -> FameAnnotationsCli.run(flags, out, err);
            case "fit" -> FameNativeCli.run(flags, out, err);
            case "fit-original" -> FameOriginalCli.run(flags, out, err);
            default -> {
                err.println("FAIL2. Unknown fame operation '" + args[0] + "'. Use fame --help.");
                yield 2;
            }
        };
    }
}
