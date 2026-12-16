/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class HyprcolocCli {
    private HyprcolocCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HyprcolocPrepare.HELP); out.print(HyprcolocCredibleSet.HELP);
            out.print(HyprcolocOriginal.HELP);
            out.print(HyprcolocNative.HELP);
            return 0;
        }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        try {
            if (op.equals("coloc")) return HyprcolocNative.run(rest, out, err);
            if (op.equals("fit-original")) {
                var opts = FollowupSupport.options(rest, HyprcolocOriginal.OPTIONS);
                return VariantScoreAnalysis.execute("hyprcoloc", op, opts, out, err,
                        (dir,manifest,warnings) -> HyprcolocOriginal.run(opts,dir,manifest,warnings));
            }
            if (op.equals("credible-set")) {
                var opts = FollowupSupport.options(rest, HyprcolocCredibleSet.OPTIONS);
                return VariantScoreAnalysis.execute("hyprcoloc", op, opts, out, err,
                        (dir,manifest,warnings) -> HyprcolocCredibleSet.run(opts,dir,manifest,warnings));
            }
            if (op.equals("prepare")) {
                var opts = FollowupSupport.options(rest, HyprcolocPrepare.OPTIONS);
                return VariantScoreAnalysis.execute("hyprcoloc", op, opts, out, err,
                        (dir,manifest,warnings) -> HyprcolocPrepare.run(opts,dir,manifest,warnings));
            }
            throw new IllegalArgumentException("Unknown operation " + op);
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See hyprcoloc --help.");
            return 2;
        }
    }
}
