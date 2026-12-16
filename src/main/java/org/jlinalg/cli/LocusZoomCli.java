/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class LocusZoomCli {
    private LocusZoomCli() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || args[0].equals("--help")) {
            out.print(LocusZoomNative.HELP);
            out.print(LocusZoomOriginal.HELP);
            return 0;
        }
        String[] options = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "plot" -> LocusZoomNative.run(options, out, err);
            case "plot-original" -> LocusZoomOriginal.run(options, out, err);
            default -> {
                err.println("FAIL2. Unknown locuszoom operation. See locuszoom --help.");
                yield 2;
            }
        };
    }
}
