/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Set;

final class PascalCli {
    private PascalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.println("PASCAL gene and pathway scoring for human GWAS");
            PascalNative.run(new String[]{"gene-sum", "--help"}, out, err);
            PascalNative.run(new String[]{"pathway", "--help"}, out, err);
            out.print(PascalOriginal.HELP);
            return 0;
        }
        return switch (args[0]) {
            case "gene-sum", "pathway" -> PascalNative.run(args, out, err);
            case "gene-original", "pathway-original" -> PascalOriginal.run(args, out, err);
            default -> {
                err.println("FAIL2. Unknown PASCAL operation " + args[0] + ". See pascal --help.");
                yield 2;
            }
        };
    }
}
