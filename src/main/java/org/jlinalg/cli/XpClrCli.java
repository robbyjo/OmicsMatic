/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class XpClrCli {
    private XpClrCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("""
                    xpclr scan                  Scan for cross-population selection in Java.
                    xpclr scan-original         Run the original Harding Python implementation.
                    xpclr scan-legacy-original  Run the original Chen version 1.0 executable.
                    xpclr export-text           Convert two sample groups from VCF into XP-CLR text inputs.
                    xpclr select-windows        Rank Harding windows and merge selected intervals.
                    Add --help after an operation for its options and outputs.
                    """);
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "scan" -> XpClrScan.run(tail, out, err);
            case "scan-original", "scan-legacy-original" -> XpClrOriginal.run(args, out, err);
            case "export-text" -> XpClrExport.run(tail, out, err);
            case "select-windows" -> XpClrWindows.run(tail, out, err);
            default -> {
                err.println("FAIL2. Unknown XP-CLR operation. See xpclr --help.");
                yield 2;
            }
        };
    }
}
