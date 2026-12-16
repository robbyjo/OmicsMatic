/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Set;

final class VerifyBamId2Cli {
    private VerifyBamId2Cli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.println("verifybamid2 ancestry-aware sequence contamination and study QC");
            VerifyBamId2Native.run(new String[]{"likelihood","--help"},out,err);
            VerifyBamId2Native.run(new String[]{"filter","--help"},out,err);
            out.print(VerifyBamId2Original.HELP);
            return 0;
        }
        return switch (args[0]) {
            case "likelihood", "filter" -> VerifyBamId2Native.run(args,out,err);
            case "estimate-original" -> VerifyBamId2Original.run(args,out,err);
            default -> {
                err.println("FAIL2. Unknown verifybamid2 operation "+args[0]+". See verifybamid2 --help.");
                yield 2;
            }
        };
    }
}
