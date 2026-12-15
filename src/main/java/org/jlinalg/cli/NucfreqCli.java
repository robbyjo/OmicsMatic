/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

final class NucfreqCli {
    private NucfreqCli() {}

    private static final String HELP = """
            nucfreq count --input SORTED.bam --out NEW [--index INDEX]
              [--regions contig:start-end,...] [--bed intervals.bed] [--minobed N] [--all true|false]
              [--freey true|false] [--zerostart true|false] [--ylim N]
              Compute A/C/G/T and first/second support per position, a discordant BED and a frequency plot.
            nucfreq original --input SORTED.bam --out NEW [--index INDEX.bai|INDEX.csi]
              [--regions contig:start-end,...] [--bed FILE] [--minobed N] [--all true|false]
              [--format png|svg|pdf] [--width N] [--height N] [--dpi N] [--ylim N]
              [--freey true|false] [--legend true|false] [--zerostart true|false] [--font-size N]
              [--soft true|false] [--minclip N] [--repeatmasker FILE] [--psvsites FILE]
              [--threads N] [--python EXE] [--timeout SECONDS]
              Run the unmodified NucPlot.py, identical to v0.1, with its plotting and BED outputs.
              Intervals are zero-based, end-exclusive. BED output uses identical start and end positions.
              The default BED cutoff is second-most-common count >= 2. Use --minobed 0 for every position.
              Exit 3 means a prerequisite is unavailable. Exit 2 means the analysis failed.
              See WARNINGS.md and, for an original process, original.log in the new output directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String operation = args[0];
            if (!operation.equals("count") && !operation.equals("original"))
                throw new IllegalArgumentException("Choose nucfreq count or original");
            boolean original = operation.equals("original");
            var allowed = new HashSet<>(original ? NucfreqOriginal.OPTIONS : NucfreqNative.options(operation));
            allowed.add("out");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("nucfreq", operation, options, out, err, (dir, manifest, warnings) -> {
                if (original) NucfreqOriginal.run(options, dir, manifest, warnings);
                else NucfreqNative.run(operation, options, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See nucfreq --help.");
            return 2;
        }
    }
}
