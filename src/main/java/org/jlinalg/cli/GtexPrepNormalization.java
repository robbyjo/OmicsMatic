/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.Normal;


/** The column and row transformations used by Broad pyQTL 0.1.10. */
final class GtexPrepNormalization {
    private GtexPrepNormalization() {}

    enum Storage {
        INTEGER, FLOAT, DOUBLE;
        double log2(double x) {
            return this == FLOAT ? GtexNumpyLog2.value((float) x) : GtexNumpyLog2.value(x);
        }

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
        for (int j = 0; j < samples; j++) {
            // pandas sums physical sample columns contiguously, unlike the source TMM work array.
            double raw = columnSum(counts,j,0,counts.length,arithmetic);
            libraries[j] = raw * (factors[j] / geometricMean);
        }
        return libraries;
    }

    // The NumPy reduction iterator supplies contiguous chunks of up to 8,192 values.
    static double columnSum(double[][] rows, int col, int first, int size, Storage precision) {
        double total = 0;
        for (int offset = 0; offset < size; offset += 8192) {
            int block = Math.min(8192, size - offset);
            total = precision.cast(total + pairwiseSum(rows, col, first + offset, block, precision));
        }
        return total;
    }

    // Each contiguous chunk uses NumPy's eight-lane summation (PW_BLOCKSIZE=128).
    private static double pairwiseSum(double[][] rows, int col, int first, int size, Storage precision) {
        if (size < 8) {
            double total = 0;
            for (int i = first; i < first + size; i++) if (!Double.isNaN(rows[i][col])) total = precision.cast(total + rows[i][col]);
            return total;
        }
        if (size > 128) {
            int half = (size / 2) & ~7;
            return precision.cast(pairwiseSum(rows,col,first,half,precision) + pairwiseSum(rows,col,first+half,size-half,precision));
        }
        double[] lane = new double[8];
        int grouped = size & ~7;
        for (int i = 0; i < grouped; i++) {
            double x = rows[first+i][col];
            if (!Double.isNaN(x)) lane[i&7] = precision.cast(lane[i&7] + x);
        }
        double firstHalf = precision.cast(precision.cast(lane[0]+lane[1]) + precision.cast(lane[2]+lane[3]));
        double secondHalf = precision.cast(precision.cast(lane[4]+lane[5]) + precision.cast(lane[6]+lane[7]));
        double total = precision.cast(firstHalf + secondHalf);
        for (int i = grouped; i < size; i++) if (!Double.isNaN(rows[first+i][col])) total = precision.cast(total + rows[first+i][col]);
        return total;
    }

    private static double factor(double[][] y, double[] lib, int sample, int ref, Storage precision) {
        double[] m = new double[y.length], a = new double[y.length], variance = new double[y.length];
        int n = 0;
        for (double[] row : y) {
            double obs = row[sample], reference = row[ref];
            double x = precision.cast(obs / lib[sample]), r = precision.cast(reference / lib[ref]);
            double ratio = precision.log2(precision.cast(x / r));
            double abundance = precision.cast(.5 * (precision.log2(x) + precision.log2(r)));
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
            num = columnSum(floatTerms,0,0,retained,Storage.FLOAT);
            den = columnSum(floatTerms,1,0,retained,Storage.FLOAT);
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
