/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

/** Region-set motif enrichment for human chromatin accessibility studies. */
final class PyCisTargetCli {
    private PyCisTargetCli() {}

    static int run(String[] raw,PrintStream out,PrintStream err) {
        String[] args = Arrays.stream(raw).filter(k->!k.equals("--no-config") && !k.equals("--no-log")).toArray(String[]::new);
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {
            out.println("pycisTarget region-set motif enrichment");
            out.println("  pycistarget map --help       Map labeled accessibility regions to a database BED.");
            out.println("  pycistarget dem --help       Compare motif scores between supplied foreground and background regions.");
            out.println("  pycistarget original --help  Run the original cisTarget or DEM analysis in an authorized environment.");
            out.println("  pycistarget study --help     Prepare named topic and differential-accessibility sets for P008.");
            return 0;
        }
        return switch (args[0]) {
            case "original" -> PyCisTargetOriginal.run(Arrays.copyOfRange(args,1,args.length),out,err);
            case "study" -> PyCisTargetStudy.run(args,out,err);
            case "map" -> PyCisTargetMap.run(args,out,err);
            case "dem" -> PyCisTargetDem.run(args,out,err);
            default -> {
                err.println("FAIL2. Unknown operation. Run pycistarget --help.");
                yield 2;
            }
        };
    }
}
