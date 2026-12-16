/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class PhylipCli {
    private PhylipCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || isHelp(args[0])) {
            out.println("PHYLIP consensus trees and bootstrap support");
            out.print(PhylipConsensus.HELP);
            out.print(PhylipOriginalCli.HELP);
            return 0;
        }
        String[] options = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "consensus" -> {
                if (options.length == 0 || (options.length == 1 && isHelp(options[0]))) {
                    out.print(PhylipConsensus.HELP);
                    yield 0;
                }
                yield PhylipConsensus.run(options, out, err);
            }
            case "consensus-original" -> {
                if (options.length == 0 || (options.length == 1 && isHelp(options[0]))) {
                    out.print(PhylipOriginalCli.HELP);
                    yield 0;
                }
                yield PhylipOriginalCli.run(options, out, err);
            }
            default -> {
                err.println("FAIL2. Unknown PHYLIP operation '" + args[0]
                        + "'. Use phylip --help to list the available commands.");
                yield 2;
            }
        };
    }

    private static boolean isHelp(String value) {
        return value.equals("--help") || value.equals("-h") || value.equals("help");
    }
}
