/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class UkbnmrCli {
    private UkbnmrCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(UkbnmrExtract.HELP);
            out.print(UkbnmrOriginal.HELP);
            out.print(UkbnmrNative.HELP);
            return 0;
        }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        try {
            if (op.equals("ratios")) return UkbnmrNative.run(rest, out, err);
            if (op.equals("correct-original")) {
                var opts = FollowupSupport.options(rest, UkbnmrOriginal.OPTIONS);
                return VariantScoreAnalysis.execute("ukbnmr", op, opts, out, err,
                        (dir,manifest,warnings) -> UkbnmrOriginal.run(opts,dir,manifest,warnings));
            }
            if (op.equals("prepare-rap") || op.equals("extract-biomarkers")) {
                var opts = FollowupSupport.options(rest, UkbnmrExtract.OPTIONS);
                return VariantScoreAnalysis.execute("ukbnmr", op, opts, out, err,
                        (dir,manifest,warnings) -> UkbnmrExtract.run(op,opts,dir,manifest,warnings));
            }
            throw new IllegalArgumentException("Unknown operation " + op);
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ukbnmr --help.");
            return 2;
        }
    }
}
