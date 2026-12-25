/* SPDX-License-Identifier: GPL-3.0-or-later
 * DESeq2 1.52.0, R/core.R (replaceOutliers, refitWithoutOutliers,
 * robustMethodOfMomentsDisp through nOrMoreInCell)
 * and R/results.R. Java implementation for unweighted matrix designs. */
package org.jlinalg.sequence;

import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import jdistlib.F;

/**
 * Cook's distances for a fixed DESeq2 model matrix. Reuse one instance for
 * every feature. Count replacement is explicit and separate from diagnostics.
 */
public final class Deseq2Cooks {
    private static final MathContext R_DIGITS = new MathContext(15, RoundingMode.HALF_EVEN);
    private final int samples, terms, eligible, largestCell;
    private final int[][] cells;
    private final double cutoff;

    /** A robust dispersion for diagnostics, all distances, and the eligible maximum (NaN if unavailable). */
    public record Result(double dispersion, double[] distances, double maximum) {}

    /** A flagged row may have no replaceable outlier. The mask marks assignments even if counts are unchanged. */
    public record Replacement(boolean flagged, int[] counts, boolean[] replaced) {}

    /** Each row is a sample. Replicates must agree on every column, including continuous covariates. */
    public Deseq2Cooks(double[][] design) {
        if (design == null || design.length == 0 || design[0] == null || design[0].length == 0)
            throw new IllegalArgumentException("Supply a nonempty model matrix for Cook's distances");
        samples = design.length;
        terms = design[0].length;
        Map<String,List<Integer>> groups = new HashMap<>();
        for (int i = 0; i < samples; i++) {
            if (design[i] == null || design[i].length != terms)
                throw new IllegalArgumentException("Inconsistent model matrix width at sample " + (i+1));
            StringBuilder key = new StringBuilder();
            for (double value : design[i]) {
                if (!Double.isFinite(value))
                    throw new IllegalArgumentException("Nonfinite model matrix value at sample " + (i+1));
                key.append(token(value)).append('_');
            }
            groups.computeIfAbsent(key.toString(), k -> new ArrayList<>()).add(i);
        }
        List<int[]> retained = new ArrayList<>();
        int count = 0, largest = 0;
        for (List<Integer> group : groups.values()) {
            if (group.size() < 3) continue;
            int first = group.get(0);
            for (int i : group)
                for (int j = 0; j < terms; j++)
                    if (design[first][j] != design[i][j]) throw ambiguous(i);
            retained.add(group.stream().mapToInt(Integer::intValue).toArray());
            count += group.size();
            largest = Math.max(largest, group.size());
        }
        // nOrMoreInCell uses "_" separators but robustMethodOfMomentsDisp
        // concatenates the same values without separators. An accidental
        // merge matters only if the merged cell can enter the variance.
        if (count > 0 && terms > 1) {
            Map<String,Integer> compact = new HashMap<>();
            groups.forEach((key, group) -> {
                int size = compact.merge(key.replace("_", ""), group.size(), Integer::sum);
                if (size >= 3 && size > group.size()) throw ambiguous(group.get(0));
            });
        }
        cells = retained.toArray(int[][]::new);
        eligible = count;
        largestCell = largest;
        cutoff = samples > terms ? F.quantile(.99, terms, samples - terms, true, false) : Double.NaN;
    }

    private static IllegalArgumentException ambiguous(int index) {
        return new IllegalArgumentException("Ambiguous DESeq2 Cook's groups at sample " + (index+1)
                + ". Distinct model rows share an R text key. Use the original R workflow for this design.");
    }

    // R's default numeric as.character uses 15 significant digits and
    // prefers fixed notation when it is no wider than scientific notation.
    private static String token(double x) {
        if (x == 0) return "0";
        if (x == 1) return "1";
        BigDecimal value = new BigDecimal(x, R_DIGITS).stripTrailingZeros();
        String fixed = value.toPlainString();
        int power = value.precision() - value.scale() - 1;
        String scientific = value.scaleByPowerOfTen(-power).toPlainString()
                + (power < 0 ? "e-" : "e+") + (Math.abs(power) < 10 ? "0" : "") + Math.abs(power);
        return fixed.length() <= scientific.length() ? fixed : scientific;
    }

    /** The 99th percentile of F(p, m-p), or NaN without residual degrees of freedom. */
    public double cutoff() { return cutoff; }

    /** Samples in cells with at least three observations, including the sample itself. */
    public int eligibleSamples() { return eligible; }

    /** Samples in design cells reaching the replacement threshold, including the sample itself. */
    public boolean[] replaceable(int minReplicates) {
        if (minReplicates < 3)
            throw new IllegalArgumentException("Count replacement requires at least three replicates per design cell");
        boolean[] mask = new boolean[samples];
        for (int[] cell : cells)
            if (cell.length >= minReplicates)
                for (int i : cell) mask[i] = true;
        return mask;
    }

    private void checkMask(double[] distances, boolean[] replaceable) {
        if (distances == null || replaceable == null || distances.length != samples || replaceable.length != samples)
            throw new IllegalArgumentException("Match original Cook's distances and replacement mask to the design rows");
    }

    /**
     * After a nonzero row was refitted, use this maximum for every feature.
     * All replaceable columns are zeroed before applying the three-replicate rule.
     * If every sample is replaceable, DESeq2 sets the maximum to NA.
     */
    public double maskedMaximum(double[] originalDistances, boolean[] replaceable) {
        checkMask(originalDistances, replaceable);
        for (boolean value : replaceable)
            if (!value) return maximum(originalDistances, replaceable);
        return Double.NaN;
    }

    private double maximum(double[] distances, boolean[] mask) {
        if (samples <= terms || eligible == 0) return Double.NaN;
        double max = Double.NEGATIVE_INFINITY;
        for (int[] cell : cells)
            for (int i : cell) max = Math.max(max, mask != null && mask[i] ? 0 : distances[i]);
        return max;
    }

    /**
     * Apply replaceOutliers to one feature using its original Cook's distances.
     * Any exceedance flags the row for refitting, including those in small cells.
     * An unavailable distance cannot select a sample or trigger a refit on its own.
     * Use this step only if at least one design cell qualifies for replacement.
     */
    public Replacement replace(int[] counts, double[] factors, double[] distances, boolean[] replaceable) {
        checkMask(distances, replaceable);
        if (counts == null || factors == null || counts.length != samples || factors.length != samples)
            throw new IllegalArgumentException("Match counts and normalization factors to the design rows");
        int[] result = counts.clone();
        boolean[] replaced = new boolean[samples];
        boolean flagged = false, assign = false;
        for (int i = 0; i < samples; i++) {
            if (counts[i] < 0 || !(factors[i] > 0 && Double.isFinite(factors[i])))
                throw new IllegalArgumentException("Check count and normalization factor at sample " + (i+1));
            if (distances[i] > cutoff) {
                flagged = true;
                replaced[i] = replaceable[i];
                assign |= replaced[i];
            }
        }
        if (!assign) return new Replacement(flagged, result, replaced);

        // One trimmed mean over all samples, before any replacements. Avoid a
        // rounded partial sum moving the mean across an integer after rescaling.
        double[] normalized = new double[samples];
        for (int i = 0; i < samples; i++) {
            normalized[i] = counts[i] / factors[i];
            if (!Double.isFinite(normalized[i]))
                throw new IllegalArgumentException("Nonfinite normalized count at sample " + (i+1));
        }
        Arrays.sort(normalized);
        int trim = samples / 5;
        BigDecimal sum = BigDecimal.ZERO;
        for (int i = trim; i < samples - trim; i++) sum = sum.add(new BigDecimal(normalized[i]));
        double center = sum.divide(BigDecimal.valueOf(samples - 2L * trim), MathContext.DECIMAL128).doubleValue();
        for (int i = 0; i < samples; i++) {
            if (!replaced[i]) continue;
            double value = center * factors[i];
            if (!Double.isFinite(value) || value >= Integer.MAX_VALUE + 1.0)
                throw new IllegalArgumentException("Replacement count exceeds the integer range at sample " + (i+1));
            result[i] = (int)value; // R as.integer truncates toward zero.
        }
        return new Replacement(flagged, result, replaced);
    }

    /**
     * Supply raw counts, positive normalization factors, fitted means on the
     * count scale and the full-model hat diagonal, in design order. A unit
     * leverage gives infinity for nonzero residuals and NaN for zero residuals.
     * As in R's max without na.rm, an eligible NaN propagates to the maximum.
     */
    public Result evaluate(int[] counts, double[] factors, double[] mu, double[] hat) {
        if (counts == null || factors == null || mu == null || hat == null
                || counts.length != samples || factors.length != samples
                || mu.length != samples || hat.length != samples)
            throw new IllegalArgumentException("Match counts, factors, fitted means and leverages to the model rows");
        double[] normalized = new double[samples];
        for (int i = 0; i < samples; i++) {
            if (counts[i] < 0 || !(factors[i] > 0 && Double.isFinite(factors[i]))
                    || !(mu[i] >= 0 && Double.isFinite(mu[i])))
                throw new IllegalArgumentException("Check count, normalization factor and fitted mean at sample " + (i+1));
            normalized[i] = counts[i] / factors[i];
            if (!Double.isFinite(normalized[i]))
                throw new IllegalArgumentException("Nonfinite normalized count at sample " + (i+1));
        }
        double mean = mean(normalized, samples, 0);
        double variance;
        if (eligible == 0) {
            variance = trimmedVariance(normalized, samples, samples / 8, 1.51);
        } else {
            variance = 0;
            double[] work = new double[largestCell];
            for (int[] cell : cells) {
                int n = cell.length;
                for (int j = 0; j < n; j++) work[j] = normalized[cell[j]];
                int trim = n == 3 ? 1 : n < 24 ? n / 4 : n / 8;
                double scale = n == 3 ? 2.04 : n < 24 ? 1.86 : 1.51;
                variance = Math.max(variance, trimmedVariance(work, n, trim, scale));
            }
        }
        double dispersion = Math.max(.04, (variance - mean) / (mean * mean));
        double[] distances = new double[samples];
        for (int i = 0; i < samples; i++) {
            double residual = counts[i] - mu[i], complement = 1 - hat[i];
            double v = mu[i] + dispersion * (mu[i] * mu[i]);
            distances[i] = (residual * residual / v) / terms * hat[i] / (complement * complement);
        }
        return new Result(dispersion, distances, maximum(distances, null));
    }

    private static double trimmedVariance(double[] work, int n, int trim, double scale) {
        Arrays.sort(work, 0, n);
        double center = mean(work, n, trim);
        for (int i = 0; i < n; i++) {
            double error = work[i] - center;
            work[i] = error * error;
        }
        Arrays.sort(work, 0, n);
        return scale * mean(work, n, trim);
    }

    private static double mean(double[] x, int n, int trim) {
        double sum = 0, correction = 0;
        for (int i = trim; i < n - trim; i++) {
            double add = x[i] - correction, next = sum + add;
            correction = (next - sum) - add;
            sum = next;
        }
        return sum / (n - 2 * trim);
    }
}
