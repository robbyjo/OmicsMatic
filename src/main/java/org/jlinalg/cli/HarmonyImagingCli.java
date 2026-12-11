/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class HarmonyImagingCli {
    private HarmonyImagingCli() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-config") && !s.equals("--no-log")).toArray(String[]::new);
        if (args.length == 0 || Set.of("help", "-h", "--help").contains(args[0])) {
            out.println("""
                    harmony-imaging measure  Measure fluorescence in nuclei or supplied cell regions
                    harmony-imaging export   Read and summarize original Harmony measurement exports
                    Use harmony-imaging OPERATION --help for inputs and outputs.""");
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "measure" -> HarmonyImagingMeasure.run(tail, out, err);
            case "export" -> HarmonyImagingExport.run(tail, out, err);
            default -> { err.println("FAIL2. Unknown imaging operation. See harmony-imaging --help."); yield 2; }
        };
    }
}
