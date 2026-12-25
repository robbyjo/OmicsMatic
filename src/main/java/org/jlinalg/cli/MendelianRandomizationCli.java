/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class MendelianRandomizationCli {
    private MendelianRandomizationCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","-h","--help").contains(args[0])) {
            out.print(MendelianRandomizationNative.HELP);
            out.print(EggerSimexCli.HELP);
            out.print(MendelianRandomizationOriginal.HELP);
            return 0;
        }
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("egger-simex")) return EggerSimexCli.run(rest, out, err);
        if (op.equals("ivw") || op.equals("egger")) return MendelianRandomizationNative.run(op,rest,out,err);
        if (MendelianRandomizationOriginal.OPERATIONS.contains(op)) return MendelianRandomizationOriginal.run(op,rest,out,err);
        err.println("FAIL2. Unknown MendelianRandomization operation "+op+". See mendelian-randomization --help.");
        return 2;
    }
}
