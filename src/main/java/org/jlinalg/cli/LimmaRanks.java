/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.Locale;
import jdistlib.Normal;
import jdistlib.T;

/** limma 3.46.0 geneSetTest, wilcoxGST and rankSumTestWithCorrelation.
 * Ranks, U and both tails refer to the transformed statistic, including negation for down.
 */
final class LimmaRanks {
    record Result(double meanRank, double u, double variance, double less, double greater,
                  double p, double logP, String status) {}

    private final String type, alternative;
    private final double[] transformed, ranks;
    private final double tieFactor;

    LimmaRanks(double[] values, String alternative, String type) {
        if (values == null || values.length == 0)
            throw new IllegalArgumentException("Supply a nonempty statistic vector");
        boolean positive = false, negative = false;
        for (double value : values) {
            if (!Double.isFinite(value))
                throw new IllegalArgumentException("Supply finite gene statistics");
            positive |= value > 0;
            negative |= value < 0;
        }
        String direction = match(alternative, "mixed", "either", "down", "up", "less", "greater", "two.sided");
        this.alternative = switch (direction) {
            case "less" -> "down";
            case "greater" -> "up";
            case "two.sided" -> "either";
            default -> direction;
        };
        String kind = match(type == null ? null : type.toLowerCase(Locale.ROOT), "auto", "t", "f");
        this.type = kind.equals("auto") ? (positive && negative ? "t" : "f") : kind;
        if (this.type.equals("f") && !this.alternative.equals("mixed"))
            throw new IllegalArgumentException("F-like statistics require the mixed alternative");

        transformed = values.clone();
        ranks = new double[values.length];
        Integer[] order = new Integer[values.length];
        for (int i = 0; i < order.length; i++) {
            order[i] = i;
            if (this.alternative.equals("mixed")) transformed[i] = Math.abs(values[i]);
            else if (this.alternative.equals("down")) transformed[i] = -values[i];
        }
        Arrays.sort(order, Comparator.comparingDouble(i -> transformed[i]));
        double tieSum = 0;
        for (int start = 0, end; start < order.length; start = end) {
            end = start + 1;
            while (end < order.length && transformed[order[end]] == transformed[order[start]]) end++;
            double width = end - start;
            double mid = start + (width + 1) / 2;
            for (int j = start; j < end; j++) ranks[order[j]] = mid;
            tieSum += width * (width + 1) * (width - 1);
        }
        double n = order.length;
        tieFactor = n == 1 ? 1 : 1 - tieSum / (n * (n + 1) * (n - 1));
    }

    // match.arg accepts unique prefixes. These choices have distinct initials.
    private static String match(String option, String... names) {
        if (option != null && !option.isEmpty())
            for (String name : names) if (name.startsWith(option)) return name;
        throw new IllegalArgumentException("Choose one of " + String.join(", ", names));
    }

    String type() { return type; }
    String alternative() { return alternative; }
    double[] transformed() { return transformed.clone(); }

    Result test(int[] selected) {
        return test(selected, 0, Double.POSITIVE_INFINITY);
    }

    /** Standalone helper parameters. wilcoxGST always uses zero correlation and infinite df. */
    Result test(int[] selected, double correlation, double df) {
        if (selected == null) throw new IllegalArgumentException("Supply gene indices");
        if (!(correlation >= -1 && correlation <= 1) || !(df > 0))
            throw new IllegalArgumentException("Use correlation in [-1,1] and positive degrees of freedom");
        BitSet seen = new BitSet();
        double sum = 0;
        for (int index : selected) {
            if (index < 0 || index >= ranks.length || seen.get(index))
                throw new IllegalArgumentException("Supply unique zero-based indices within the gene universe");
            seen.set(index);
            sum += ranks[index];
        }
        double m = selected.length, k = ranks.length - m;
        double u = m*k + m*(m+1)/2 - sum;
        double mu = m*k/2;
        double variance;
        if (correlation == 0 || m == 1) {
            variance = m*k*(ranks.length + 1.0)/12;
        } else {
            variance = (Math.asin(1)*m*k + Math.asin(.5)*m*k*(k-1)
                    + Math.asin(correlation/2)*m*(m-1)*k*(k-1)
                    + Math.asin((correlation+1)/2)*m*(m-1)*k) / 2 / Math.PI;
        }
        variance *= tieFactor;
        double mean = m == 0 ? Double.NaN : sum/m;
        if (variance < 0)
            return new Result(mean, u, variance, Double.NaN, Double.NaN, Double.NaN, Double.NaN,
                    "NEGATIVE_VARIANCE");

        String status = m == 0 ? "EMPTY" : k == 0 ? "FULL" : tieFactor == 0 ? "CONSTANT" : "OK";
        // Both signs of the half-unit correction are used, even at the null center.
        // Degenerate sets give two unit tails, just as in the R implementation.
        if (variance == 0) {
            if (status.equals("OK")) status = "ZERO_VARIANCE";
            else {
                boolean either = alternative.equals("either");
                return new Result(mean, u, 0, 1, 1, either ? 2 : 1, either ? Math.log(2) : 0,
                        either ? status + "_P_ABOVE_ONE" : status);
            }
        }
        double sd = Math.sqrt(variance);
        double zLess = (mu - (u - .5)) / sd;
        double zGreater = (u + .5 - mu) / sd;
        double less = lower(zLess, df, false), greater = lower(zGreater, df, false);
        boolean either = alternative.equals("either");
        double p = either ? 2*Math.min(less, greater) : greater;
        double logP = lower(either ? Math.min(zLess, zGreater) : zGreater, df, true)
                + (either ? Math.log(2) : 0);
        if (p > 1) status = status.equals("OK") ? "P_ABOVE_ONE" : status + "_P_ABOVE_ONE";
        else if (p == 0 && Double.isFinite(logP)) status = "UNDERFLOW";
        return new Result(mean, u, variance, less, greater, p, logP, status);
    }

    private static double lower(double z, double df, boolean log) {
        return Double.isInfinite(df) ? Normal.cumulative(z, 0, 1, true, log) : T.cumulative(z, df, true, log);
    }
}
