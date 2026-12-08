/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class IbdseqCli {
    private IbdseqCli() {}
    static final String SCORE_HELP = """
        ibdseq score --vcf FILE[.gz] --pairs PAIRS.tsv --out NEW [--chrom CHR[:START-END]]
            [--exclude-samples FILE --exclude-markers FILE --min-alleles 2 --r2-window 500 --r2-max 0.15]
            [--error-max 0.001 --error-prop 0.25 --ibd-lod 3 --ibd-trim 0]
            Supply sample1 and sample2 columns; repeat a sample in its own row to score HBD.
            Estimates frequencies and LD from all included VCF samples. With no region, uses the
            first eligible chromosome. Writes marker-level LOD contributions, LD exclusions and
            selected-pair segments. Segment coordinates are inclusive; LOD is before endpoint trimming.
        """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("-h", "--help", "help").contains(args[0])) {
            out.println(IbdseqPanelPrepare.HELP);
            out.println(IbdseqOriginal.HELP);
            out.print(SCORE_HELP);
            return 0;
        }
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (args[0].equals("prepare-panel")) return IbdseqPanelPrepare.run(rest, out, err);
        if (args[0].equals("detect")) return IbdseqOriginal.run(rest, out, err);
        if (!args[0].equals("score")) {
            err.println("FAIL2. Unknown ibdseq command. See ibdseq --help.");
            return 2;
        }
        if (rest.length == 1 && Set.of("-h", "--help").contains(rest[0])) {
            out.print(SCORE_HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(rest, Set.of("vcf", "pairs", "out", "chrom", "exclude-samples",
                    "exclude-markers", "min-alleles", "r2-window", "r2-max", "error-max", "error-prop",
                    "ibd-lod", "ibd-trim"));
            return VariantScoreAnalysis.execute("IBDseq", "score", opts, out, err,
                    (dir, manifest, warnings) -> IbdseqScore.run(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ibdseq score --help.");
            return 2;
        }
    }
}
