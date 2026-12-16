/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Oliver et al. R046. Consensus fitting and independent review of published programs. */
final class CnmfCli {
    private CnmfCli() {}
    private static final String HELP = """
            cnmf fit --counts RAW.tsv --k K --python EXE --out NEW
              RAW starts with cell, then one column per gene. Use nonnegative integer counts.
              --grid FIRST:LAST:STEP includes K (default K only). --seed 14 --genes 2000
              --replicates 100 --density 0.3 --top 100 --timeout 86400
            cnmf report --spectra SCORES --usage USAGES --out NEW [--layout tsv|pangi] [--top 100]
              tsv starts with gene or cell, followed by program columns 1 to K.
              pangi reads both released PanGIAtlas CSV tables including the annotation column.
            SKIP3. Restore inputs or the pinned cNMF 1.3.4 Python environment for fit.
            FAIL2. Correct reported data, parameters or runtime and retry with a new --out.
            Inspect WARNINGS.md and docs/literature/cnmf.md before interpreting programs.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var allowed = switch (args[0]) {
                case "fit" -> Set.of("counts","k","grid","seed","genes","replicates","density","top","python","timeout","out");
                case "report" -> Set.of("spectra","usage","layout","top","out");
                default -> throw new IllegalArgumentException("Choose fit or report");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("cnmf", args[0], opts, out, err, (dir,m,w) -> {
                int top = FollowupSupport.integer(opts, "top", 100, 1, 1000000);
                if (args[0].equals("fit")) {
                    CnmfRuntime.fit(opts, dir, m, w);
                    CnmfReport.run(dir.resolve("spectra.tsv"), dir.resolve("usage.tsv"), false, top, dir, m, w);
                } else {
                    boolean atlas = switch (opts.getOrDefault("layout","tsv")) {
                        case "tsv" -> false;
                        case "pangi" -> true;
                        default -> throw new IllegalArgumentException("Choose layout tsv or pangi");
                    };
                    var spectra = input(opts, "spectra");
                    var usage = input(opts, "usage");
                    m.put("spectra_sha256",spectra.sha256());
                    m.put("usage_sha256",usage.sha256());
                    CnmfReport.run(spectra.path(), usage.path(), atlas, top, dir, m, w);
                    spectra.check();
                    usage.check();
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See cnmf --help.");
            return 2;
        }
    }
}
