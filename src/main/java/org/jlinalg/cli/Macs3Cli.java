/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class Macs3Cli {
    private Macs3Cli() {}

    static int run(String[] args, PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","-h","--help").contains(args[0])) {
            out.println("MACS3 paired-fragment duplicate filtering and HMMRATAC accessibility analysis");
            out.print(Macs3Filterdup.HELP);
            out.print(Macs3Hmmratac.HELP);
            out.print(Macs3HmmratacDecode.HELP);
            return 0;
        }
        String[] options=Arrays.copyOfRange(args,1,args.length);
        return switch (args[0]) {
            case "hmmratac" -> Macs3Hmmratac.run(options,out,err);
            case "hmmratac-decode" -> Macs3HmmratacDecode.run(options,out,err);
            case "filterdup" -> Macs3Filterdup.run(options,out,err);
            default -> {
                err.println("FAIL2. Unknown MACS3 operation "+args[0]+". See macs3 --help.");
                yield 2;
            }
        };
    }
}
