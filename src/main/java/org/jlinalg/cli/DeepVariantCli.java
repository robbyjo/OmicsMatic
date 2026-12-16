/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class DeepVariantCli {
    private DeepVariantCli() {}
    private static final String HELP = """
            deepvariant call-original --reference REF.fa --reads SAMPLE.bam|SAMPLE.cram --model WGS|WES|PACBIO --expected-version 1.4.0|1.5.0 --out NEW
              Choose an optional interval with --region CONTIG:START-END or --regions-bed TARGETS.bed.
              Additional options: --gvcf true|false --shards N --executable PATH --timeout SECONDS.
              Uses an installed original caller with its trained model and indexed inputs.
            deepvariant audit-gvcf --gvcf CALLS.g.vcf.gz --region CONTIG:START-END [--comparison OTHER.g.vcf.gz] --out NEW
              Both files must use the same reference assembly and sample. Coordinates are 1-based and inclusive.
              Reports reference blocks, no-call blocks, variant-record spans and gaps. Compares exact block boundaries and base classifications.
              Inspect analysis-status.json and WARNINGS.md. Supply missing prerequisites for SKIP3 or correct invalid inputs for FAIL2.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            Set<String> keys = switch (op) {
                case "call-original" -> DeepVariantOriginal.OPTIONS;
                case "audit-gvcf" -> Set.of("gvcf","comparison","region","out");
                default -> throw new IOException("Unknown DeepVariant operation "+op);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), keys);
            return VariantScoreAnalysis.execute("DeepVariant", op, opts, out, err, (dir, manifest, warnings) -> {
                if (op.equals("call-original")) DeepVariantOriginal.run(opts, dir, manifest, warnings);
                else DeepVariantGvcf.run(opts, dir, manifest, warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See deepvariant --help.");
            return 2;
        }
    }
}
