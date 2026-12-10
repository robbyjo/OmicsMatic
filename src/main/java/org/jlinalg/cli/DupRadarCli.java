/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class DupRadarCli {
    private DupRadarCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("dupRadar RNA-seq duplication quality control");
            out.print(DupRadarNative.HELP);
            out.print(DupRadarExpressionBins.HELP);
            out.print(DupRadarOriginal.HELP);
            return 0;
        }
        String operation = args[0];
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (operation) {
            case "rates", "fit" -> DupRadarNative.run(operation, tail, out, err);
            case "expression-bins" -> DupRadarExpressionBins.run(tail, out, err);
            case "analyze-original" -> DupRadarOriginal.run(operation, tail, out, err);
            default -> {
                err.println("FAIL2. Unknown dupRadar operation " + operation + ". See dupradar --help.");
                yield 2;
            }
        };
    }
}
