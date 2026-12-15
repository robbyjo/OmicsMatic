/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class SteinbockCli {
    private SteinbockCli() {}
    static final String HELP = """
            steinbock measure|intensities --image STACK.tiff --mask LABELS.tiff --panel panel.csv --out NEW
              Batch mode uses --images DIR --masks DIR and matches acquisition names.
              measure also writes region properties. Images are channel-first grayscale TIFF pages.
              --aggregate mean|sum|min|max|median|std|var   --mask-dtype uint16|uint32   --image-dtype float32|float64
            steinbock regionprops --mask LABELS.tiff --out NEW [--mask-dtype uint16|uint32]
              Measure area, zero-based row/column centroid, major/minor axes and eccentricity. Batch: --masks DIR.
            steinbock hot-pixels --image STACK.tiff --out NEW [--threshold 50]
              Write filtered float32 channel pages. Batch: --images DIR.
            steinbock original --help
              Run steinbock with its installed dependencies. See the original command help for input requirements.
            Exit 0 completed, 2 failed, 3 skipped. See WARNINGS.md for recovery instructions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("original"))
            return SteinbockOriginal.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP); return 0;
        }
        String operation = args[0];
        try {
            var keys = switch (operation) {
                case "measure", "intensities" -> Set.of("image","images","mask","masks","panel","aggregate","mask-dtype","image-dtype","out");
                case "regionprops" -> Set.of("mask","masks","mask-dtype","out");
                case "hot-pixels" -> Set.of("image","images","threshold","out");
                default -> throw new IllegalArgumentException("Unknown steinbock operation " + operation);
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), keys);
            return VariantScoreAnalysis.execute("steinbock", operation, options, out, err,
                    (directory, manifest, warnings) -> SteinbockNative.run(operation, options, directory, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See steinbock --help.");
            return 2;
        }
    }
}
