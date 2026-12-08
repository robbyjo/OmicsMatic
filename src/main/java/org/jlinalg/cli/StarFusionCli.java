/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

final class StarFusionCli {
    private StarFusionCli() {}
    static final String HELP = """
        star-fusion assign --predictions UNABRIDGED.tsv[.gz] --out NEW
            Estimate junction and spanning support by EM on the supplied candidate set for one sample.
            Requires JunctionReads and SpanningFrags and both gene and breakpoint columns.
        star-fusion ffpm --predictions CALLS.tsv[.gz] (--total-fragments N | --junctions Chimeric.out.junction[.gz]) --out NEW
            Calculate FFPM from est_J and est_S using the original library size.
        star-fusion filter-ffpm --predictions CALLS.tsv[.gz] [--min-ffpm 0.1] --out NEW
            Keep FFPM at or above the threshold. All three operations write predictions.tsv.
        """ + StarFusionCarriers.HELP + StarFusionOriginal.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) { out.print(HELP); return 0; }
        String operation = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (operation.equals("original")) return StarFusionOriginal.run(rest, out, err);
        try {
            Set<String> keys = switch (operation) {
                case "assign" -> Set.of("predictions", "out");
                case "ffpm" -> Set.of("predictions", "total-fragments", "junctions", "out");
                case "filter-ffpm" -> Set.of("predictions", "min-ffpm", "out");
                case "carriers" -> Set.of("associations", "assays", "out");
                default -> throw new IllegalArgumentException("Unknown STAR-Fusion operation " + operation);
            };
            if (rest.length == 1 && rest[0].equals("--help")) { out.print(HELP); return 0; }
            var options = FollowupSupport.options(rest, keys);
            return VariantScoreAnalysis.execute("STAR-Fusion", operation, options, out, err, (dir, manifest, warnings) -> {
                manifest.put("upstream_version", "1.10.1");
                switch (operation) {
                    case "assign" -> StarFusionQuantification.assign(options, dir, manifest, warnings);
                    case "ffpm" -> StarFusionQuantification.ffpm(options, dir, manifest);
                    case "filter-ffpm" -> StarFusionQuantification.filter(options, dir, manifest);
                    case "carriers" -> StarFusionCarriers.run(options, dir, manifest, warnings);
                    default -> throw new AssertionError(operation);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See star-fusion --help.");
            return 2;
        }
    }
}
