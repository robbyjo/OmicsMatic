/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.List;

final class ArtmsCli {
    private ArtmsCli() {}

    private static final String HELP = """
            artms prepare --evidence evidence.txt --keys keys.txt --out NEW
              [--contrasts FILE] [--filters true|false] [--protein-groups remove|keep]
              [--contaminants true|false] [--modification AB|APMS|PH|UB|AC]
              Convert label-free MaxQuant evidence to MSstats feature intensities.
            artms spectral-counts --evidence evidence.txt --keys keys.txt --out NEW
              Summarize MS/MS counts by protein and experimental condition.
            artms quantify-native --evidence evidence.txt --keys keys.txt --contrasts contrasts.txt --out NEW
              [--modification AB|PH] [--design independent|paired] One fraction and one light run per cell.
              Default is one independent A-B contrast. Explicit design accepts multiple A-B lines or
              MSstats TSV weights (Label then conditions). Fit selected groups jointly. Pair by BioReplicate
              only with verified identities and one run in every selected condition for each subject.
              Review results/paired-support.tsv. Only one independent pair produces planning tables.
              Use results/finite-tests.tsv for review. Check WARNINGS.md for omitted or unconverged fits.
              Exit 3 skips missing files. Exit 2 fails invalid or unreportable analyses.
            artms quantify --evidence evidence.txt --keys keys.txt --contrasts contrasts.txt --out NEW
              [--settings artms.yaml] [--rscript EXE] [--r-library DIR] [--timeout-seconds N]
              Fit the original artMS 1.18.0 label-free workflow with MSstats 4.8.7.
              Supply artMS run keys and contrasts. The default is the released abundance configuration.
              Exit 3 skips an unavailable input or runtime. Exit 2 indicates an invalid input or failed fit.
              On failure, see WARNINGS.md and original.log in the new output directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        try {
            boolean original = operation.equals("quantify");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    original ? ArtmsOriginal.OPTIONS : operation.equals("quantify-native")
                            ? ArtmsQuantification.OPTIONS : ArtmsNative.options(operation));
            return VariantScoreAnalysis.execute("artms", operation, options, out, err, (dir, manifest, warnings) -> {
                if (original) ArtmsOriginal.run(options, dir, manifest, warnings);
                else if (operation.equals("quantify-native")) ArtmsQuantification.run(options, dir, manifest, warnings);
                else ArtmsNative.run(operation, options, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See artms --help.");
            return 2;
        }
    }
}
