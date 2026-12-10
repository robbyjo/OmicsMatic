/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class MvmapitCli {
    private MvmapitCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("Univariate marginal epistasis testing for quantitative traits");
            out.println("  mvmapit univariate --help           Native Java MAPIT");
            out.println("  mvmapit univariate-original --help  Upstream mvMAPIT R package");
            return 0;
        }
        String[] flags = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "univariate" -> MvmapitUnivariateCli.run(flags, out, err);
            case "univariate-original" -> MvmapitOriginalCli.run(flags, out, err);
            default -> {
                err.println("FAIL2: Unknown mvmapit operation '" + args[0] + "'. Use mvmapit --help.");
                yield 2;
            }
        };
    }
}
