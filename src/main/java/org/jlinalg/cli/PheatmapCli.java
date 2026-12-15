/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

final class PheatmapCli {
    private PheatmapCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(PheatmapNative.HELP);
            out.print(PheatmapOriginal.HELP);
            out.print(PheatmapComposition.HELP);
            return 0;
        }
        String operation = args[0];
        try {
            var keys = switch (operation) {
                case "draw" -> PheatmapNative.OPTIONS;
                case "render-original" -> PheatmapOriginal.OPTIONS;
                case "prepare-composition" -> PheatmapComposition.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown pheatmap operation " + operation);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), keys);
            return VariantScoreAnalysis.execute("pheatmap", operation, opts, out, err, (dir, manifest, warnings) -> {
                switch (operation) {
                    case "draw" -> PheatmapNative.run(opts, dir, manifest, warnings);
                    case "render-original" -> PheatmapOriginal.run(opts, dir, manifest, warnings);
                    case "prepare-composition" -> PheatmapComposition.run(opts, dir, manifest, warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pheatmap --help.");
            return 2;
        }
    }
}
