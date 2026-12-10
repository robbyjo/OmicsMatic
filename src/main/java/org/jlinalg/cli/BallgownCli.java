/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class BallgownCli {
    private BallgownCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("""
                    Read StringTie expression estimates and analyze assembled transcriptomes with Ballgown
                      ballgown expression --help           Export an expression matrix in Java
                      ballgown expression-original --help  Export expression with the R package
                      ballgown stattest-original --help    Test differential expression with the R package
                    """.stripTrailing());
            return 0;
        }
        String operation = args[0];
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (operation) {
            case "expression" -> BallgownNativeCli.run(operation, tail, out, err);
            case "expression-original", "stattest-original" -> BallgownOriginalCli.run(operation, tail, out, err);
            default -> {
                err.println("FAIL2. Unknown Ballgown operation '" + operation + "'. Use ballgown --help.");
                yield 2;
            }
        };
    }
}
