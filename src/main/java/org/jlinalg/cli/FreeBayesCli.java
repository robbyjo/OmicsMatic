/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class FreeBayesCli {
    private FreeBayesCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.println("""
                    freebayes call-original  Call variants with the upstream historical executable.
                    freebayes observations   Count reference and alternate observations in aligned reads.
                    freebayes allele-table   Extract per-sample allele counts and genotype phase from VCF.
                    freebayes par-filter     Compare the sperm study's released script and Methods filters.
                    freebayes baf            Calculate autosomal B-allele fractions at supplied panel SNPs.
                    Add --help after an operation for the required inputs and outputs.
                    """);
            return 0;
        }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        return switch (args[0]) {
            case "call-original" -> FreeBayesOriginal.run(tail, out, err);
            case "observations" -> FreeBayesObservations.run(tail, out, err);
            case "allele-table", "par-filter", "baf" -> FreeBayesProducts.run(args[0], tail, out, err);
            default -> {
                err.println("FAIL2. Unknown FreeBayes operation. See freebayes --help.");
                yield 2;
            }
        };
    }
}
