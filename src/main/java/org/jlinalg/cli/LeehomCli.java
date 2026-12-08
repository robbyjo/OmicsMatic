/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class LeehomCli {
    private LeehomCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(LeehomProcess.HELP);
            out.print(LeehomOriginal.HELP);
            return 0;
        }
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        return switch(args[0]) {
            case "process" -> LeehomProcess.run(rest,out,err);
            case "original" -> LeehomOriginal.run(rest,out,err);
            default -> { err.println("FAIL2. Unknown leeHom command. See leehom --help."); yield 2; }
        };
    }
}
