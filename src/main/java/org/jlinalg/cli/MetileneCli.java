/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class MetileneCli {
    static final String HELP = """
            metilene prepare --samples MANIFEST --group-a A --group-b B --scale fraction|percent|counts --out NEW
                MANIFEST is a TSV with sample, group and bedgraph columns. Use sorted zero-based half-open tracks.
                Writes matrix.tsv with group labels, union segment ends, fractional methylation and NA for missing cells.
            metilene filter --calls TEN_COLUMN_METILENE_TSV --out NEW [--profile original|p174-discovery|p174]
                Original defaults: q < 0.05, absolute mean difference >= 0.10, >= 10 CpGs, length >= 0.
                P174 discovery requires positive length; P174 signature requires q < 0.01 and absolute difference > 0.10.
                Override --max-q, --min-difference, --min-cpgs or --min-length. Supply fractions, including group means.
                Writes filtered.tsv, differences.bedGraph and summary.tsv. See docs/literature/metilene/NATIVE.md.
            """ + MetileneStats.HELP + MetileneOriginal.HELP;

    private MetileneCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "-h", "--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (Set.of("original-discover", "original-regions", "original-cpg").contains(op))
            return MetileneOriginal.run(op, rest, out, err);
        if (Set.of("region-stats", "cpg-stats").contains(op))
            return MetileneStats.run(op, rest, out, err);
        if (!op.equals("prepare") && !op.equals("filter")) {
            err.println("FAIL2. Unknown metilene operation. See metilene --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(rest, op.equals("prepare")
                    ? Set.of("samples", "group-a", "group-b", "scale", "out")
                    : Set.of("calls", "profile", "max-q", "min-difference", "min-cpgs", "min-length", "out"));
            return VariantScoreAnalysis.execute("metilene", op, options, out, err, (work, manifest, warnings) -> {
                if (op.equals("prepare")) MetileneInputs.prepare(options, work, manifest, warnings);
                else MetileneFilter.filter(options, work, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See metilene --help.");
            return 2;
        }
    }
}
