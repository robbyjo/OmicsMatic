/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Set;

final class VerifyBamIdCli {
    private VerifyBamIdCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.println("verifybamid first-generation sample identity and contamination estimates");
            VerifyBamIdEstimate.run(new String[]{"estimate","--help"},out,err);
            out.print(VerifyBamIdOriginal.HELP);
            return 0;
        }
        return switch (args[0]) {
            case "estimate" -> VerifyBamIdEstimate.run(args,out,err);
            case "estimate-original" -> VerifyBamIdOriginal.run(args,out,err);
            default -> {
                err.println("FAIL2. Unknown verifybamid operation "+args[0]+". See verifybamid --help.");
                yield 2;
            }
        };
    }
}
