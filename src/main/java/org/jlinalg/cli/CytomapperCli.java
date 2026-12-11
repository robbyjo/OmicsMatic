/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class CytomapperCli {
    private CytomapperCli() { }

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-config") && !s.equals("--no-log")).toArray(String[]::new);
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.println("""
                cytomapper marker-review   Measure marker intensities in segmented cells and check labels
                cytomapper plot-pixels     Render multiplexed marker images with original cytomapper
                cytomapper plot-cells      Render phenotype labels on segmentation masks with original cytomapper
                cytomapper brush-gate      Apply a supplied rectangle with the original cytomapperShiny selection helper
                Use cytomapper OPERATION --help for input formats.""");
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "brush-gate" -> CytomapperBrushGate.run(tail,out,err);
            case "marker-review" -> CytomapperMarkerReview.run(tail, out, err);
            case "plot-cells", "plot-pixels" -> CytomapperOriginal.run(args[0], tail, out, err);
            default -> { err.println("FAIL2. Unknown operation. See cytomapper --help."); yield 2; }
        };
    }
}
