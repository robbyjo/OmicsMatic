/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;

/** Quantitative stages of the MosCoverY v1 exome coverage workflow. */
public final class MoscoverNativeCli {
    private MoscoverNativeCli() {}

    public static final String HELP = """
        moscovery normalize --regions FILE --groups FILE --id ID --out NEW
        moscovery estimate --scores FILE --out NEW

        Regions: headerless chrom/start/end/median_depth BED, optionally gzipped.
        Groups: headerless chrom/start/end/chrY_flag/subclass TSV. The numerator uses chromosome chrY.
        score.tsv contains id and chrY_norm. targets.tsv retains the matched per-target ratios.
        estimate accepts tab-separated id and chrY_norm with a header. It centers scores on 0.5
        and exports the strict Q1 - 1.5 IQR call and both the script and stated equation for cell fraction.
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args.length == 0) throw new IOException("Specify normalize or estimate");
            String operation = args[0];
            Set<String> allowed = switch (operation) {
                case "normalize" -> Set.of("regions", "groups", "id", "out");
                case "estimate" -> Set.of("scores", "out");
                default -> throw new IOException("Unknown MosCoverY operation " + operation);
            };
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("moscovery", operation, options, out, err, (work, manifest, warnings) -> {
                manifest.put("source_release", "ValeraKus/mLOY_Exomes v1");
                manifest.put("source_commit", "9244f6760b0a3200ad45389a65798217a05a49dc");
                if (operation.equals("normalize")) MoscoverNativeNormalize.run(options, work, manifest, warnings);
                else MoscoverNativeEstimate.run(options, work, manifest, warnings);
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See moscovery --help.");
            return 2;
        }
    }

    static String field(double x) {
        if (Double.isNaN(x)) return "NA";
        if (x == Double.POSITIVE_INFINITY) return "Inf";
        if (x == Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(x);
    }

    static double number(String text, String label) throws IOException {
        return switch (text) {
            case "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> {
                try {
                    yield Double.parseDouble(text);
                } catch (NumberFormatException e) {
                    throw new IOException(label + " is not numeric: " + text);
                }
            }
        };
    }

    // R median() propagates any missing value and computes the mean of the middle pair.
    static double median(double[] array) {
        if (array.length == 0) return Double.NaN;
        Arrays.sort(array);
        if (Double.isNaN(array[array.length-1])) return Double.NaN;
        int upper = array.length / 2;
        if ((array.length & 1) == 1 || array[upper-1] == array[upper]) return array[upper];
        double sum = array[upper-1] + array[upper];
        if (Double.isInfinite(sum) && Double.isFinite(array[upper-1]) && Double.isFinite(array[upper])) {
            return array[upper-1] / 2 + array[upper] / 2;
        }
        return sum / 2;
    }
}
