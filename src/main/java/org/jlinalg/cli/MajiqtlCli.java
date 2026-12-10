/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class MajiqtlCli {
    private MajiqtlCli() {}

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(a -> !a.equals("--no-config") && !a.equals("--no-log"))
                .toArray(String[]::new);
        if (args.length == 0 || Set.of("help", "-h", "--help").contains(args[0])) {
            out.print("""
                    MAJIQTL splicing-QTL statistics
                    associate-original Run the original PSI or beta-binomial association model
                    sgene-original     Run the original weighted sGene discovery workflow
                    weighted-test      Calibrate correlated junction and SNP tests using matched null draws
                    effect-threshold   Test fitted splicing effects against a specified magnitude
                    sgene-fdr          Adjust across genes in an original sGene summary, separately per weight
                    Use majiqtl OPERATION --help for inputs and outputs.
                    """);
            return 0;
        }
        String[] options = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "effect-threshold" -> MajiqtlThresholdCli.run(options, out, err);
            case "sgene-fdr" -> MajiqtlFdrCli.run(options, out, err);
            case "associate-original", "sgene-original" -> MajiqtlOriginalCli.run(args[0], options, out, err);
            case "weighted-test" -> MajiqtlNativeCli.run(args, out, err);
            default -> {
                err.println("FAIL2. Unknown MAJIQTL operation '" + args[0] + "'. See majiqtl --help.");
                yield 2;
            }
        };
    }
}
