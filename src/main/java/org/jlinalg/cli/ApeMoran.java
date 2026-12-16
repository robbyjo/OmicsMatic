/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.List;
import java.util.Set;
import jdistlib.Normal;

/** Global Moran test with ape's row standardization, randomization variance and tail convention. */
final class ApeMoran {
    record Result(double observed, double expected, double sd, double probability, boolean missing) {
        String[] fields() {
            return new String[]{missing ? "NA" : Double.toString(observed), Double.toString(expected),
                    missing ? "NA" : Double.toString(sd), missing ? "NA" : Double.toString(probability)};
        }
    }

    private ApeMoran() {}

    static Result calculate(double[] response, double[][] input, boolean removeMissing, boolean scaled,
                            String alternative, List<String> warnings) {
        if (!Set.of("two.sided", "less", "greater").contains(alternative))
            throw new IllegalArgumentException("Choose two.sided, less or greater for --alternative");
        double expected = -1.0 / (response.length - 1);
        int[] keep = new int[response.length];
        int n = 0;
        for (int i = 0; i < response.length; i++)
            if (!Double.isNaN(response[i])) keep[n++] = i;
        if (n != response.length) {
            if (!removeMissing) {
                warnings.add("Missing observations leave I, its standard deviation and its p-value unavailable. To omit them, set --na-rm true.");
                return new Result(Double.NaN, expected, Double.NaN, Double.NaN, true);
            }
            warnings.add("Removed " + (response.length - n) + " observations and their weight rows and columns. The expected value uses the original sample size, as in ape.");
        }
        if (n < 2) throw new IllegalArgumentException("Fewer than two observations remain in the weights matrix");
        double[] centered = new double[n], rowSums = new double[n], colSums = new double[n];
        double mean = 0;
        for (int i = 0; i < n; i++) mean += response[keep[i]];
        mean /= n;
        double varianceSum = 0, fourthSum = 0;
        double[] divisors = new double[n];
        for (int i = 0; i < n; i++) {
            centered[i] = response[keep[i]] - mean;
            double square = centered[i] * centered[i];
            varianceSum += square;
            fourthSum += square * square;
            for (int j = 0; j < n; j++) divisors[i] += input[keep[i]][keep[j]];
            if (divisors[i] == 0) divisors[i] = 1;
        }
        double cross = 0, s1 = 0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double wij = input[keep[i]][keep[j]] / divisors[i];
                double symmetricSum = wij + input[keep[j]][keep[i]] / divisors[j];
                s1 += .5 * symmetricSum * symmetricSum;
                cross += wij * centered[i] * centered[j];
                rowSums[i] += wij;
                colSums[j] += wij;
            }
        }
        double total = Arrays.stream(rowSums).sum();
        double observed = (n / total) * (cross / varianceSum);
        if (scaled) {
            double[] weighted = new double[n];
            for (int i = 0; i < n; i++) weighted[i] = rowSums[i] * centered[i];
            double wm = Arrays.stream(weighted).average().orElseThrow(), spread = 0;
            for (double x : weighted) spread += (x - wm) * (x - wm);
            observed /= (n / total) * Math.sqrt(spread / varianceSum);
        }
        double s2 = 0;
        for (int i = 0; i < n; i++) s2 += (rowSums[i] + colSums[i]) * (rowSums[i] + colSums[i]);
        double size = n, totalsq = total * total;
        double kurtosis = size * fourthSum / (varianceSum * varianceSum);
        double first = size * ((size * size - 3 * size + 3) * s1 - size * s2 + 3 * totalsq);
        double second = kurtosis * (size * (size - 1) * s1 - 2 * size * s2 + 6 * totalsq);
        double variance = (first - second) / ((size - 1) * (size - 2) * (size - 3) * totalsq)
                - 1 / ((size - 1) * (size - 1));
        double sd = Math.sqrt(variance);
        if (Double.isNaN(observed) && alternative.equals("two.sided"))
            throw new IllegalArgumentException("The two-sided test is undefined for these values and weights. Check for a constant response or zero total weights.");
        double lower = Normal.cumulative(observed, expected, sd, true, false);
        double p = switch (alternative) {
            case "less" -> lower;
            case "greater" -> 1 - lower;
            default -> observed <= expected ? 2 * lower : 2 * (1 - lower);
        };
        if (!Double.isFinite(p)) warnings.add("The randomization variance or test probability is undefined for this input. Inspect sample size, weights and response variation.");
        return new Result(observed, expected, sd, p, false);
    }
}
