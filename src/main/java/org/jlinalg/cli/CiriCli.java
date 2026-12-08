/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class CiriCli {
    private CiriCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "-h", "--help").contains(args[0])) {
            out.println(CiriJunctions.HELP);
            out.println(CiriMatrix.HELP);
            out.println(CiriStudy.HELP);
            out.println(CiriCortexCandidates.HELP);
            out.println(CiriOriginal.HELP);
            return 0;
        }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        try {
            return switch (op) {
                case "quantify" -> {
                    if (rest.length == 1 && Set.of("--help", "-h").contains(rest[0])) {
                        out.print(CiriJunctions.HELP);
                        yield 0;
                    }
                    var options = FollowupSupport.options(rest, Set.of("circles", "genome-bam", "junction-bam",
                            "anchor", "library-type", "no-fsj", "out"));
                    yield VariantScoreAnalysis.execute("CIRI", op, options, out, err,
                            (dir, manifest, warnings) -> CiriJunctions.run(options, dir, manifest, warnings));
                }
                case "matrix" -> CiriMatrix.run(rest, out, err);
                case "cortex-candidates" -> CiriCortexCandidates.run(rest, out, err);
                case "cohort-overlap" -> CiriStudy.run(op, rest, out, err);
                case "detect-original", "quantify-original" -> CiriOriginal.run(op, rest, out, err);
                default -> throw new IllegalArgumentException("Unknown ciri command " + op);
            };
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ciri --help.");
            return 2;
        }
    }
}
