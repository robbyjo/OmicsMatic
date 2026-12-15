/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class GlnexusCli {
    private GlnexusCli() {}

    private static final Set<String> OPTIONS = Set.of("gvcf-list", "caller-config", "bed", "threads",
            "mem-gbytes", "glnexus", "timeout", "out");
    private static final String HELP = """
            glnexus joint-call --gvcf-list FILE --caller-config PRESET_OR_YAML --out NEW
              [--bed TARGETS.bed] [--threads N] [--mem-gbytes N] [--glnexus EXECUTABLE] [--timeout SECONDS]

            Use the original GLnexus 1.4.1 executable to generate cohort.bcf from gVCFs.
            List one gVCF path per line. Relative paths resolve beside the list. Use sample IDs
            unique to each input. Match the preset or YAML and BED targets to the study.
            Without --bed GLnexus analyzes the full contigs declared in the gVCF headers.
            For missing prerequisites, read WARNINGS.md and set --glnexus to the installed executable.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("joint-call")) throw new IllegalArgumentException("Expected joint-call");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("GLnexus", "joint-call", options, out, err, (products, manifest, warnings) ->
                    GlnexusOriginal.run(options, products, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See glnexus --help.");
            return 2;
        }
    }
}
