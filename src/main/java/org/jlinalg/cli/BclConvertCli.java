/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class BclConvertCli {
    private BclConvertCli() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-config") && !s.equals("--no-log")).toArray(String[]::new);
        if (args.length == 0 || Set.of("help","-h","--help").contains(args[0])) {
            out.println("""
                    bcl-convert demultiplex       Convert BCL clusters using a v2 sample sheet and cycle masks
                    bcl-convert report            Read a BCL Convert Demultiplex_Stats.csv
                    bcl-convert convert-original  Invoke an installed Illumina BCL Convert executable
                    Use bcl-convert OPERATION --help for supported inputs and outputs.""");
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "demultiplex" -> BclConvertDemultiplex.run(tail, out, err);
            case "report" -> BclConvertReport.run(tail, out, err);
            case "convert-original" -> BclConvertOriginal.run(tail, out, err);
            default -> { err.println("FAIL2. Unknown BCL Convert operation. See bcl-convert --help."); yield 2; }
        };
    }
}
