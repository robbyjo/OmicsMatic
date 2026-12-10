/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class FitHiChIPCli {
    private FitHiChIPCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || help(args[0])) {
            out.print(FitHiChIPCoverage.HELP);
            out.print(FitHiChIPExpected.HELP);
            out.print(FitHiChIPMerge.HELP);
            out.print(FitHiChIPOriginal.HELP);
            return 0;
        }
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "coverage-bias" -> FitHiChIPCoverage.run(rest, out, err);
            case "score-expected" -> FitHiChIPExpected.run(rest, out, err);
            case "merge" -> FitHiChIPMerge.run(rest, out, err);
            case "call-original" -> FitHiChIPOriginal.run(args[0], rest, out, err);
            default -> {
                err.println("FAIL2. Unknown operation " + args[0] + ". See fit-hichip --help.");
                yield 2;
            }
        };
    }

    static boolean help(String arg) {
        return arg.equals("--help") || arg.equals("-h") || arg.equals("help");
    }
}
