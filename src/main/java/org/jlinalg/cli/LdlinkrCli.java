/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class LdlinkrCli {
    private LdlinkrCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("""
                    ldlinkr proxy             Find proxies for a marker in a local phased population reference.
                    ldlinkr hap               Count observed haplotypes across one to 30 reference markers.
                    ldlinkr proxy-original    Run LDproxy through a selected original LDlinkR package.
                    ldlinkr hap-original      Run LDhap through a selected original LDlinkR package.
                    Add --help after an operation for its inputs and output files.
                    """);
            return 0;
        }
        return switch (args[0]) {
            case "proxy" -> LdlinkrProxy.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            case "hap" -> LdlinkrHap.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            case "proxy-original", "hap-original" -> LdlinkrOriginal.run(args, out, err);
            default -> {
                err.println("FAIL2. Unknown LDlinkR operation. See ldlinkr --help.");
                yield 2;
            }
        };
    }
}
