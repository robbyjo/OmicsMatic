/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class DragenCli {
    private DragenCli() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-log") && !s.equals("--no-config")).toArray(String[]::new);
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.println("""
                    dragen align-call-original   Run licensed DRAGEN germline alignment and single-sample calling
                    dragen joint-trio-original   Joint-genotype three gVCFs with their pedigree in licensed DRAGEN
                    dragen released-variants     Read the published AJHG supplemental variant tables
                    dragen trio-candidates       Review existing DRAGEN de novo candidate annotations
                    dragen dragmap-index         Build a reusable hash table with the open-source DRAGMAP mapper
                    dragen dragmap-align         Align DNA reads with the open-source DRAGMAP mapper
                    Use dragen OPERATION --help for inputs, output and runtime requirements.""");
            return 0;
        }
        var tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "released-variants" -> DragenReleasedVariants.run(tail, out, err);
            case "trio-candidates" -> DragenTrioCandidates.run(tail, out, err);
            case "dragmap-index", "dragmap-align" -> DragenDragmap.run(args[0], tail, out, err);
            case "align-call-original", "joint-trio-original" -> DragenOriginal.run(args[0], tail, out, err);
            default -> {
                err.println("FAIL2. Unknown DRAGEN operation '" + args[0] + "'. See dragen --help.");
                yield 2;
            }
        };
    }
}
