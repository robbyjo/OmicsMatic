/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class Impute5Cli {
    private Impute5Cli() { }
    static final String HELP = """
            impute5 impute-original --reference PANEL --target PHASED.vcf.gz|BCF --region CHR:START-END
              [--buffer-region CHR:START-END] --executable PATH --out NEW [--expected-version 1.2.1]
              [--map FILE] [--threads N] [--out-ap-field true|false] [--out-gp-field true|false]
              [--bcftools PATH] [--timeout SECONDS]
              Run an independently authorized local IMPUTE5 1.1.4, 1.1.5, 1.2.0 or 1.2.1 executable.
              Supply prephased target genotypes and a release-compatible reference. The R037 authors ran
              1.1.5 on indexed reference/target VCF with --region chrN --threads 25 --out-gp-field true.
              Legacy 1.1.x also supports indexed IMP5. For XCF keep .bin and .fam beside the .bcf.
              Run once per chunk, specifying its output core and enclosing input buffer on the same
              assembly. Coordinates are one-based inclusive. Use a bare contig and omit the buffer
              to pass a whole-chromosome request with the original default.
              --out-ap-field retains separate haplotype ALT probabilities for parent-of-origin analyses.
              --out-gp-field requests genotype probabilities. Successful output includes imputed.vcf.gz
              and original.log. BCF or CSI-indexed input inspection uses local bcftools.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("parental-dosage")) {
            return Impute5Parental.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        }
        if (args.length > 0 && args[0].equals("panel-summary")) {
            return Impute5PanelSummary.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        }
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            out.print(Impute5Parental.HELP);
            out.print(Impute5PanelSummary.HELP);
            return 0;
        }
        try {
            if (!args[0].equals("impute-original")) throw new IllegalArgumentException("Unknown IMPUTE5 operation: " + args[0]);
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Impute5Original.OPTIONS);
            return VariantScoreAnalysis.execute("impute5", args[0], opts, out, err,
                    (dir, manifest, warnings) -> Impute5Original.run(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See impute5 --help.");
            return 2;
        }
    }
}
