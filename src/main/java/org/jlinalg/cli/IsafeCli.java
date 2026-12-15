/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class IsafeCli {
    private IsafeCli() {}
    static final String HELP = """
            isafe score (--hap FILE | --vcf FILE) --out NEW [--mode isafe|safe]
              Score polarized haplotypes with native Java SAFE or integrated iSAFE.
              Use --region CHR:START-END or --chrom CHR --center POS (inclusive ±400000 bp).
              A region is required for VCF. HAP input is position followed by phased 0/1 columns.
              VCF options: --case-samples FILE --control-vcf FILE --control-samples FILE
                --ancestral-fasta FILE --force-random true --control-rate 0.1 --seed 0
              Scan options: --min-sites 1000 --min-span 200000 --window 300 --step 150
                --top-k 1 --max-rank 15 --max-freq 0.95 --max-gap 10000 --ignore-gaps false
                --output-psi true --lead-ld true [--lead-pos POS]
            isafe rank --scores FILE --center POS --out NEW [--ld-column NAME]
              Rank every row in a regional score table and plot score against position.
            isafe original --help
              Run the authors' Python iSAFE distribution with configured prerequisites.
            Exit codes: 0 completed, 2 failed, 3 skipped. Inspect WARNINGS.md when present.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("original"))
            return IsafeOriginal.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        try {
            var keys = switch (op) {
                case "score" -> IsafeNative.OPTIONS;
                case "rank" -> IsafeRank.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown iSAFE operation " + op);
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("isafe",op,options,out,err,(dir,m,warnings) -> {
                if (op.equals("score")) IsafeNative.run(options,dir,m,warnings);
                else IsafeRank.run(options,dir,m,warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See isafe --help.");
            return 2;
        }
    }
}
