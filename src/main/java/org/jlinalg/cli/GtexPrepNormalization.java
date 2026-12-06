/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.Normal;

/** The column and row transformations used by Broad pyQTL 0.1.10. */
final class GtexPrepNormalization {
    private GtexPrepNormalization() {}

    enum Storage {
        INTEGER, FLOAT, DOUBLE;
        double cast(double x) {
            return switch (this) {
                case INTEGER -> (long) x;
                case FLOAT -> (float) x;
                case DOUBLE -> x;
            };
        }
    }

    static double[] sums(double[][] matrix, int samples) {
        double[] totals = new double[samples];
        for (var row : matrix) {
            for (int j = 0; j < samples; j++) totals[j] += row[j];
        }
        return totals;
    }

    /** Computes pyQTL's effective library sizes on all count rows, before the expression filter. */
    static double[] effectiveLibraries(double[][] counts, int samples) {
        return effectiveLibraries(counts, samples, Storage.DOUBLE);
    }

    static double[] effectiveLibraries(double[][] counts, int samples, Storage storage) {
        double[][] y = Arrays.stream(counts).filter(row -> {
            for (double x : row) if (x > 0) return true;
            return false;
        }).toArray(double[][]::new);
        if (y.length == 0) throw new IllegalArgumentException("TMM needs at least one gene with a positive read count.");
        Storage arithmetic = storage == Storage.FLOAT ? Storage.FLOAT : Storage.DOUBLE;
        double[] libraries = sums(y, samples);
        if (arithmetic == Storage.FLOAT) {
            Arrays.fill(libraries, 0);
            for (var row : y) for (int j = 0; j < samples; j++) libraries[j] = (float) (libraries[j] + row[j]);
        }
        double[] f75 = new double[samples];
        double[] column = new double[y.length];
        for (int j = 0; j < samples; j++) {
            for (int i = 0; i < y.length; i++) column[i] = arithmetic.cast(y[i][j] / libraries[j]);
            Arrays.sort(column);
            double rank = .75 * (y.length - 1);
            int low = (int) rank, high = (int) Math.ceil(rank);
            f75[j] = column[low] + (rank - low) * (column[high] - column[low]);
        }
        double mean = Arrays.stream(f75).average().orElseThrow();
        int ref = 0;
        for (int j = 1; j < samples; j++) {
            if (Math.abs(f75[j] - mean) < Math.abs(f75[ref] - mean)) ref = j;
        }
        double[] factors = new double[samples];
        for (int j = 0; j < samples; j++) factors[j] = factor(y, libraries, j, ref, arithmetic);
        double geometricMean = Math.exp(Arrays.stream(factors).map(Math::log).average().orElseThrow());
        double[] cpmLibraries = new double[samples];
        for (var row : counts) for (int j = 0; j < samples; j++)
            if (!Double.isNaN(row[j])) cpmLibraries[j] += row[j];
        for (int j = 0; j < samples; j++) {
            // pandas' physical float32 Parquet columns use a contiguous pairwise reduction for the CPM library.
            double raw = arithmetic == Storage.FLOAT ? pairwiseFloatSum(counts, j, 0, counts.length) : cpmLibraries[j];
            libraries[j] = raw * (factors[j] / geometricMean);
        }
        return libraries;
    }

    // NumPy's eight-lane contiguous float32 sum (PW_BLOCKSIZE=128).
    static float pairwiseFloatSum(double[][] rows, int col, int first, int size) {
        if (size < 8) {
            float total = 0;
            for (int i = first; i < first + size; i++) if (!Double.isNaN(rows[i][col])) total += (float) rows[i][col];
            return total;
        }
        if (size > 128) {
            int half = (size / 2) & ~7;
            return pairwiseFloatSum(rows,col,first,half) + pairwiseFloatSum(rows,col,first+half,size-half);
        }
        float[] lane = new float[8];
        int grouped = size & ~7;
        for (int i = 0; i < grouped; i++) if (!Double.isNaN(rows[first+i][col])) lane[i&7] += (float) rows[first+i][col];
        float total = ((lane[0]+lane[1])+(lane[2]+lane[3]))+((lane[4]+lane[5])+(lane[6]+lane[7]));
        for (int i = grouped; i < size; i++) if (!Double.isNaN(rows[first+i][col])) total += (float) rows[first+i][col];
        return total;
    }

    /**
     * Splits off the exactly representable binary exponent. Forming log(x)/log(2) for tiny
     * fractions can split equal TMM abundances by one ulp and move entire tied groups across a trim boundary.
     */
    static double log2(double x) {
        if (!(x > 0) || !Double.isFinite(x)) return Math.log(x);
        int exponent = Math.getExponent(x);
        if (exponent == Double.MIN_EXPONENT - 1) {
            // Normalize subnormals before extracting the significand.
            exponent = Math.getExponent(Math.scalb(x, 54)) - 54;
        }
        double mantissa = Math.scalb(x, -exponent);
        if (mantissa > Math.sqrt(2.0)) {
            mantissa *= .5;
            exponent++;
        }
        return exponent + Math.log1p(mantissa - 1.0) / Math.log(2.0);
    }

    private static double factor(double[][] y, double[] lib, int sample, int ref, Storage precision) {
        double[] m = new double[y.length], a = new double[y.length], variance = new double[y.length];
        int n = 0;
        for (double[] row : y) {
            double obs = row[sample], reference = row[ref];
            double x = precision.cast(obs / lib[sample]), r = precision.cast(reference / lib[ref]);
            double ratio = precision.cast(log2(precision.cast(x / r)));
            double abundance = precision.cast(.5 * (precision.cast(log2(x)) + precision.cast(log2(r))));
            if (!Double.isFinite(ratio) || !Double.isFinite(abundance) || abundance <= -1e10) continue;
            m[n] = ratio;
            a[n] = abundance;
            double vo = precision.cast(precision.cast(precision.cast(lib[sample]-obs) / lib[sample]) / obs);
            double vr = precision.cast(precision.cast(precision.cast(lib[ref]-reference) / lib[ref]) / reference);
            variance[n++] = precision.cast(vo + vr);
        }
        double[] sortedM = sorted(m, n), sortedA = sorted(a, n);
        int loM = (int) Math.floor(.3 * n) + 1, loA = (int) Math.floor(.05 * n) + 1;
        double num = 0, den = 0;
        double[][] floatTerms = precision == Storage.FLOAT ? new double[n][2] : null;
        int retained = 0;
        for (int i = 0; i < n; i++) {
            double rankM = rank(sortedM, m[i]), rankA = rank(sortedA, a[i]);
            if (rankM < loM || rankM > n + 1 - loM || rankA < loA || rankA > n + 1 - loA) continue;
            double weight = 1.0 / variance[i], term = m[i] / variance[i];
            if (floatTerms == null) {
                if (!Double.isNaN(term)) num += term;
                if (!Double.isNaN(weight)) den += weight;
            } else {
                floatTerms[retained][0] = (float) term;
                floatTerms[retained++][1] = (float) weight;
            }
        }
        // The source does not replace an undefined TMM factor with unity.
        if (floatTerms != null) {
            num = pairwiseFloatSum(floatTerms,0,0,retained);
            den = pairwiseFloatSum(floatTerms,1,0,retained);
        }
        return Math.pow(2, precision.cast(num / den));
    }

    private static double[] sorted(double[] values, int n) {
        double[] sorted = Arrays.copyOf(values, n);
        Arrays.sort(sorted);
        return sorted;
    }

    private static int boundary(double[] sorted, double value, boolean after) {
        int lo = 0, hi = sorted.length;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (sorted[mid] < value || (after && sorted[mid] == value)) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }

    private static double rank(double[] sorted, double value) {
        return (boundary(sorted, value, false) + 1.0 + boundary(sorted, value, true)) / 2;
    }

    /** pyQTL assigns the median of occupied target ranks to ties, in the input dtype. */
    static void quantiles(double[][] a, int samples, Storage storage) {
        int n = a.length;
        if (n == 0) return;
        double[] target = new double[n], col = new double[n];
        for (int j = 0; j < samples; j++) {
            for (int i = 0; i < n; i++) col[i] = a[i][j];
            Arrays.sort(col);
            for (int i = 0; i < n; i++) target[i] += col[i];
        }
        for (int i = 0; i < n; i++) target[i] = storage.cast(target[i] / samples);
        for (int j = 0; j < samples; j++) {
            for (int i = 0; i < n; i++) col[i] = a[i][j];
            Arrays.sort(col);
            for (double[] row : a) {
                double x = row[j];
                if (Double.isNaN(x)) {
                    row[j] = Double.NaN;
                    continue;
                }
                int lo = boundary(col, x, false), hi = boundary(col, x, true);
                int left = (lo + hi - 1) >>> 1, right = (lo + hi) >>> 1;
                double sum = target[left] + target[right];
                if (storage == Storage.FLOAT) sum = (float) sum;
                row[j] = storage.cast(sum * .5);
            }
        }
    }

    static void inverseNormal(double[][] rows, int samples) {
        double[] normal = new double[2 * samples + 1];
        for (int i = 2; i < normal.length; i++) normal[i] = Normal.quantile((.5 * i) / (samples + 1), 0, 1, true, false);
        for (double[] row : rows) {
            double[] sorted = sorted(row, row.length);
            if (Double.isNaN(sorted[sorted.length - 1])) {
                Arrays.fill(row, Double.NaN); // scipy.stats.rankdata's propagate policy
            } else {
                for (int j = 0; j < samples; j++) row[j] = normal[(int) (2 * rank(sorted, row[j]))];
            }
        }
    }
}
