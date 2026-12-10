/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class Ggplot2Cli {
    private Ggplot2Cli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(Ggplot2Native.HELP);
            out.print(Ggplot2Original.HELP);
            return 0;
        }
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        return switch (args[0]) {
            case "render" -> Ggplot2Native.run(rest,out,err);
            case "render-original" -> Ggplot2Original.run(rest,out,err);
            default -> { err.println("FAIL2. Unknown ggplot2 command "+args[0]+". See ggplot2 --help."); yield 2; }
        };
    }
}
