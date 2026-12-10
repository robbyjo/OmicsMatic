/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class RannCli {
    private RannCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("""
                    Search for Euclidean nearest neighbors in numeric coordinate tables
                      rann nn2 --help           Search in Java
                      rann nn2-original --help  Search with the original RANN package
                      rann graph --help         Build a distance-weighted undirected graph
                    """.stripTrailing());
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "nn2" -> RannNativeCli.run(tail, out, err);
            case "nn2-original" -> RannOriginalCli.run(tail, out, err);
            case "graph" -> RannGraphCli.run(tail, out, err);
            default -> {
                err.println("FAIL2. Unknown RANN command '" + args[0] + "'. See rann --help.");
                yield 2;
            }
        };
    }
}
