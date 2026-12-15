/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.List;

final class PmdtoolsCli {
    private PmdtoolsCli() {}

    private static final String HELP = """
            pmdtools terminal --input alignments.sam|bam --out NEW [--positions 0,1,2,-1,-2,-3]
              Select MD-tagged alignments with a qualifying terminal mismatch. Output: filtered.sam
            pmdtools score --input alignments.sam|bam --out NEW [--minimum-score N] [--maximum-score N]
              Compute damage scores and optionally filter by score. The lower bound is inclusive and the upper exclusive.
            Common native options: --library double|single, --min-baseq N, --min-mapq N, --existing-score reject|recompute
            Score context: --context all|cpg|exclude-cpg|udg-half
            pmdtools original --operation terminal|score|filter|deamination|first --input alignments.sam|bam --out NEW
              Select --edition tag (Python 3) or paper-link (Python 2.7). Also accepts gzip SAM, --python EXE
              and --timeout-seconds N. For deamination use --range N. For filter supply a score bound.
            Exit codes: 0 completed, 2 failed, 3 skipped. See WARNINGS.md and, for original runs, original.log.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        try {
            boolean original = op.equals("original");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    original ? PmdtoolsOriginal.OPTIONS : PmdtoolsNative.options(op));
            return VariantScoreAnalysis.execute("pmdtools", op, options, out, err, (directory, manifest, warnings) -> {
                if (original) PmdtoolsOriginal.run(options, directory, manifest, warnings);
                else PmdtoolsNative.run(op, options, directory, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pmdtools --help.");
            return 2;
        }
    }
}
