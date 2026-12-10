/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class SmeCli {
    private SmeCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h") || args[0].equals("help")) {
            out.println("Sparse marginal epistasis testing for quantitative traits");
            out.println("  sme mask --help          Build functional and LD masks for PLINK BIM rows");
            out.println("  sme fit --help           Native Java SME");
            out.println("  sme fit-original --help  Upstream SME R package");
            return 0;
        }
        String[] flags = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "mask" -> SmeMaskCli.run(flags, out, err);
            case "fit" -> SmeNativeCli.run(flags, out, err);
            case "fit-original" -> SmeOriginalCli.run(flags, out, err);
            default -> {
                err.println("FAIL2: Unknown sme operation '" + args[0] + "'. Use sme --help.");
                yield 2;
            }
        };
    }
}
