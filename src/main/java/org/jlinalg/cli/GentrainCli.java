/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;

/** Exports an existing EGT cluster model for downstream analyses such as zCall calibration. */
final class GentrainCli {
    private GentrainCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(GentrainClusters.HELP);
            return 0;
        }
        try {
            if (!args[0].equals("clusters")) throw new IllegalArgumentException("Unknown GenTrain operation " + args[0]);
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), GentrainClusters.OPTIONS);
            return VariantScoreAnalysis.execute("gentrain", "clusters", options, out, err,
                    (dir, manifest, warnings) -> GentrainClusters.run(options, dir, manifest, warnings));
        } catch (IllegalArgumentException invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See gentrain --help.");
            return 2;
        }
    }
}
