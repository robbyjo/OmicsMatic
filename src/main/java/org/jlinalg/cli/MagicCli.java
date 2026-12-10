/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class MagicCli {
    private MagicCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("""
                    Diffuse expression values over a cell graph with MAGIC
                      magic impute --help           Run native Java graph diffusion
                      magic impute-original --help  Run the original magic-impute 3.0.0 package
                      magic violin --help           Plot imputed expression by cell group
                    """.stripTrailing());
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "impute" -> MagicNativeCli.run(tail, out, err);
            case "impute-original" -> MagicOriginalCli.run(tail, out, err);
            case "violin" -> MagicViolinCli.run(tail, out, err);
            default -> {
                err.println("FAIL2. Unknown MAGIC command '" + args[0] + "'. Use magic --help.");
                yield 2;
            }
        };
    }
}
