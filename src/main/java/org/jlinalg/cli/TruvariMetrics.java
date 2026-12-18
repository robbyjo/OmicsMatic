/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Map;

/** Recompute the unweighted Truvari 4.1.0 bench statistics from summary.json. */
final class TruvariMetrics {
    private TruvariMetrics() {}

    /** Write a single checked row. A defined F1 of zero is still a result. */
    static boolean summarize(Path json, Path table) throws IOException {
        if (!(SimpleJson.parse(Files.readString(json)) instanceof Map<?,?> summary))
            throw new IOException("Expected a Truvari summary JSON object");
        long matchedBase = count(summary,"TP-base");
        long matchedComp = count(summary,"TP-comp");
        long fn = count(summary,"FN");
        long fp = count(summary,"FP");
        long base = total(summary,"base cnt",matchedBase,fn);
        long comp = total(summary,"comp cnt",matchedComp,fp);

        // utils.performance_metrics uses separate true positives and denominators.
        // If either set is empty the original suppresses all three statistics.
        Double precision = null, recall = null, f1 = null;
        if (base > 0 && comp > 0) {
            precision = ratio(matchedComp,comp);
            recall = ratio(matchedBase,base);
            double sum = recall + precision;
            if (sum != 0) f1 = 2 * ((recall * precision) / sum);
        }
        String row = matchedBase+"\t"+matchedComp+"\t"+fn+"\t"+fp+"\t"
                +checked(summary,"precision",precision)+"\t"+checked(summary,"recall",recall)+"\t"
                +checked(summary,"f1",f1)+"\n";
        Files.writeString(table,"TP-base\tTP-comp\tFN\tFP\tprecision\trecall\tf1\n"+row,
                StandardOpenOption.CREATE_NEW);
        return f1 != null;
    }

    private static long count(Map<?,?> summary, String key) throws IOException {
        if (!(summary.get(key) instanceof Long value) || value < 0)
            throw new IOException("Expected a nonnegative integer for Truvari "+key);
        return value;
    }

    private static long total(Map<?,?> summary, String key, long matches, long errors) throws IOException {
        if (matches > Long.MAX_VALUE - errors) throw new IOException("Truvari "+key+" overflow");
        long total = matches + errors;
        if (summary.containsKey(key) && count(summary,key) != total)
            throw new IOException("Inconsistent Truvari "+key);
        return total;
    }

    private static double ratio(long numerator, long denominator) {
        // Python divides integers before rounding to double, even above 2^53.
        return BigDecimal.valueOf(numerator).divide(BigDecimal.valueOf(denominator),
                new MathContext(50)).doubleValue();
    }

    private static String checked(Map<?,?> summary, String key, Double expected) throws IOException {
        if (!summary.containsKey(key)) throw new IOException("Missing Truvari "+key);
        Object value = summary.get(key);
        if (expected == null && value == null) return "NA";
        if (expected != null && value instanceof Number n && Double.compare(n.doubleValue(),expected) == 0)
            return Double.toString(expected);
        throw new IOException("Truvari "+key+" disagrees with the unweighted counts");
    }
}
