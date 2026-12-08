/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class AngsdCli {
    private AngsdCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("-h","--help","help").contains(args[0])) {
            out.print(AngsdCounts.HELP);out.print(AngsdXEstimate.HELP);out.print(AngsdOriginal.HELP);
            return 0;
        }
        String[] tail=Arrays.copyOfRange(args,1,args.length);
        if (args[0].equals("estimate") && tail.length==1 && Set.of("-h","--help").contains(tail[0])) {
            out.print(AngsdXEstimate.HELP);return 0;
        }
        return switch(args[0]) {
            case "counts" -> AngsdCounts.run(tail,out,err);
            case "estimate" -> AngsdXEstimate.run(tail,out,err);
            case "original" -> AngsdOriginal.run(tail,out,err);
            default -> {err.println("FAIL2. Unknown ANGSD operation. See angsd --help.");yield 2;}
        };
    }
}
