/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.*;

/** Native conditional Gaussian update and genetic-covariance phenotype selection in LTPI v1.0. */
public final class LtpiNativeCli {
    private LtpiNativeCli() {}
    public static final String HELP = """
        ltpi quantitative --con FILE --gencov FILE [--envcov FILE] --bout PREFIX [--rint] --out NEW
        ltpi select --gencov FILE --pi TARGET [--Q 30] [--r2 0] --out NEW
        Quantitative input uses IID and auxiliary trait columns. Covariances are square TSVs
        with a header and no row labels. The first genetic covariance column is the target.
        PREFIX.config_summary and PREFIX.ltpi_scores.gz provide binary configuration moments.
        --rint uses LTPI's internal tied-average rank transformation of the final scores.
        Selection includes the target in Q and requires each R2 increment to exceed --r2.
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (args.length == 0) throw new IllegalArgumentException("Specify quantitative or select");
            String op = args[0];
            Set<String> keys = switch (op) {
                case "quantitative" -> Set.of("con","gencov","envcov","bout","rint","out");
                case "select" -> Set.of("gencov","pi","Q","r2","out");
                default -> throw new IllegalArgumentException("Unknown LTPI operation " + op);
            };
            var tail = new ArrayList<String>();
            for (int i = 1; i < args.length; i++) {
                tail.add(args[i]);
                if (args[i].equals("--rint") && (i+1 == args.length || args[i+1].startsWith("--"))) tail.add("true");
            }
            var opts = FollowupSupport.options(tail.toArray(String[]::new),keys);
            if (!Set.of("true","false").contains(opts.getOrDefault("rint","false")))
                throw new IllegalArgumentException("--rint expects true or false");
            return VariantScoreAnalysis.execute("ltpi",op,opts,out,err,(work,manifest,warnings) -> {
                manifest.put("source_release","LTPI 1.0");
                if (op.equals("select")) LtpiNativeSelection.run(opts,work,manifest,warnings);
                else LtpiNativeQuantitative.run(opts,work,manifest,warnings);
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See ltpi --help.");
            return 2;
        }
    }
}
