/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class EmmaxCli {
    private EmmaxCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("""
                    emmax kinship         Estimate a Balding–Nichols or IBS matrix from PLINK TPED/TFAM.
                    emmax assoc           Test quantitative traits with the beta-07Mar2010 REML/GLS model.
                    emmax kin-original    Run a supported original emmax-kin executable.
                    emmax assoc-original  Run a supported original emmax association executable.
                    Add --help after an operation for inputs, outputs, and prerequisites.
                    """);
            return 0;
        }
        return switch (args[0]) {
            case "kinship" -> EmmaxKinshipCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            case "assoc" -> EmmaxAssociationCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            case "kin-original", "assoc-original" -> EmmaxOriginal.run(args, out, err);
            default -> {
                err.println("FAIL2. Unknown EMMAX operation. See emmax --help.");
                yield 2;
            }
        };
    }
}
