/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class LtpiCli {
    private LtpiCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "-h", "--help").contains(args[0])) {
            out.print("""
                    LTPI research phenotype scores for genome-wide association studies
                      ltpi covariance --help              Build target-first genetic and environmental matrices from LDSC
                      ltpi binary --help                  Estimate binary-trait liabilities in Java with a fixed seed
                      ltpi binary-original --help         Estimate liabilities from binary traits with upstream LTPI
                      ltpi quantitative --help            Refine binary liabilities with quantitative traits in Java
                      ltpi quantitative-original --help   Refine scores with upstream LTPI
                      ltpi select --help                  Select auxiliary traits in Java
                      ltpi select-original --help         Select traits with upstream LTPI
                      ltpi rank-int --help                Apply LTPI's standalone rank-normalization utility
                    """);
            return 0;
        }
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "covariance" -> LtpiCovariance.run(rest, out, err);
            case "binary" -> LtpiBinary.run(rest, out, err);
            case "binary-original", "quantitative-original", "select-original" ->
                LtpiOriginalCli.run(args[0], rest, out, err);
            case "quantitative", "select" -> LtpiNativeCli.run(args, out, err);
            case "rank-int" -> LtpiRankCli.run(rest, out, err);
            default -> {
                err.println("FAIL2. Unknown LTPI operation '" + args[0] + "'. See ltpi --help.");
                yield 2;
            }
        };
    }
}
