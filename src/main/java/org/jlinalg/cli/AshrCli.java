/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class AshrCli {
    private AshrCli() {}

    static final String HELP = """
            ashr original --input EFFECTS.tsv --out NEW [--rscript FILE --r-library DIR]
              Input columns: id, betahat, sebetahat. Each invocation fits one family.
              --mixcompdist uniform|halfuniform|normal|+uniform|-uniform|halfnormal
              --prior-file PRIOR.tsv [--fix-g true|false] --mixsd POSITIVE_CSV --mode NUMBER
              --method fdr|shrink or --pointmass true|false --prior nullbiased|uniform|unit
              --nullweight NUMBER --gridmult NUMBER --df NUMBER --optmethod NAME
              --ci-level PROBABILITY [--ci-lfsr PROBABILITY] --posterior-weights true|false
              --timeout-seconds 86400. See docs/literature/ashr/ADAPTER.md.
            ashr fisher --input COUNTS.tsv --out NEW [--pseudocount 0|1]
              Input columns: id, top_in, top_out, background_in, background_out.
              P244 used the full background, including top genes, and no pseudocount.
            """ + AshrNative.HELP;
    private static final List<String> PRODUCTS = List.of("results.tsv","prior.tsv","credible-intervals.tsv",
            "posterior-weights.tsv","fit-summary.tsv","effects.tsv","fisher.tsv");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String operation = args[0];
        if (Set.of("fit","posterior").contains(operation)) return AshrNative.run(args,out,err);
        try {
            Set<String> allowed = switch (operation) {
                case "original" -> AshrOriginal.OPTIONS;
                case "fisher" -> Set.of("input","pseudocount","out");
                default -> throw new IOException("Unknown ashr operation " + operation);
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), allowed);
            int[] exit = {0};
            FollowupSupport.externalTransaction(options,"ashr-" + operation,(stage,manifest) -> {
                var warnings = new ArrayList<String>();
                var details = new LinkedHashMap<String,Object>();
                manifest.put("analysis",details);
                try {
                    if (operation.equals("original")) AshrOriginal.run(options,stage,details,warnings);
                    else AshrFisher.run(options,stage,details,warnings);
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Restore the missing input or select an installed Rscript and ashr 2.2-63 library, then rerun with a new --out.");
                } catch (Exception failure) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Check the input columns, values and model options. Inspect runtime.log for R errors, then rerun with a new --out.");
                }
                if (exit[0] != 0) {
                    for (String name : PRODUCTS) Files.deleteIfExists(stage.resolve(name));
                    Path original = stage.resolve("original");
                    if (Files.exists(original)) Files.move(original,stage.resolve("diagnostic-original"));
                }
                String status = switch (exit[0]) {
                    case 2 -> "failed";
                    case 3 -> "skipped";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("analysis_status",status);
                manifest.put("warnings",warnings);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),String.join("\n\n",warnings) + "\n");
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(
                        Map.of("operation",operation,"status",status,"exit_code",exit[0])) + "\n");
            });
            Path destination = Path.of(options.get("out"));
            if (Files.isRegularFile(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (exit[0] == 0) out.println("Wrote ashr " + operation + " results to " + destination);
            return exit[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + ". See ashr --help.");
            return 2;
        }
    }
}
