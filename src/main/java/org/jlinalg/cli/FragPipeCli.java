/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class FragPipeCli {
    private FragPipeCli() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(arg -> !arg.equals("--no-config") && !arg.equals("--no-log"))
                .toArray(String[]::new);
        if (args.length == 0 || Set.of("help", "--help", "-h").contains(args[0])) {
            out.println("""
                    fragpipe run-original      Execute an installed FragPipe LFQ workflow
                    fragpipe dry-run-original  Ask the installed FragPipe to plan its commands
                    fragpipe protein-matrix    Extract measurements from a combined protein report
                    fragpipe reprint           Generate Reprint tables for a combined protein report
                    fragpipe check-centroid-original  Check centroid status with the original FragPipe reader
                    Use fragpipe <operation> --help for inputs and outputs.""");
            return 0;
        }
        var tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "reprint" -> FragPipeReprint.run(tail, out, err);
            case "check-centroid-original" -> FragPipeCentroid.run(tail, out, err);
            case "protein-matrix" -> FragPipeProteinMatrix.run(Arrays.asList(tail), out, err);
            case "run-original", "dry-run-original" -> FragPipeOriginal.run(args[0], tail, out, err);
            default -> {
                err.println("FAIL2. Unknown FragPipe operation " + args[0] + ". See fragpipe --help.");
                yield 2;
            }
        };
    }
}
