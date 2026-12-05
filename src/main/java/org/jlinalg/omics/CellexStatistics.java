/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.jlinalg.enrichment.PyScenicAucell;

/** The four estimators, empirical null comparisons and ES aggregation in perslab/CELLEX 1.2.2. */
public final class CellexStatistics {
    private static final List<String> METHODS = List.of("det", "ep", "ges", "nsi");
    private static final double TOLERANCE = Math.sqrt(Math.ulp(1.0));
    private static final int NUMPY_REDUCTION_BUFFER = 8192;

    private CellexStatistics() {}

    /** Matrices are gene by cell type. Variance is the within-type sample variance (ddof=1). */
    public record Summary(double[][] mean, double[][] variance, int[][] nonzero, int[] typeSizes) {}

    /** Reproduce the single NumPy RandomState(1).permutation(annotation) used by SummaryData. */
    public static int[] permuteLabels(int[] labels) {
        int[] indices = PyScenicAucell.permutation(labels.length, 1);
        int[] values = new int[indices.length];
        for (int i = 0; i < values.length; i++) values[i] = labels[indices[i]];
        return values;
    }

    /**
     * Compute both observed and shuffled metrics on the same retained genes and ordered cell types.
     * overallMean is NumPy's row mean over cells after preprocessing, including all cell types;
     * recovering it from type means changes GES at cancellation boundaries. No input is modified.
     */
    public static Map<String, double[][]> compute(Summary observed, Summary permuted, double[] overallMean,
                                                   int[] overallNonzero, boolean float32) {
        int genes = overallMean.length;
        int types = observed.typeSizes.length;
        if (genes == 0 || types < 2 || overallNonzero.length != genes ||
                !Arrays.equals(observed.typeSizes, permuted.typeSizes)) {
            throw new IllegalArgumentException("CELLEX needs retained genes and matching type sizes for at least two cell types");
        }
        int cells = 0;
        for (int n : observed.typeSizes) {
            if (n <= 0) throw new IllegalArgumentException("Every CELLEX cell type must have at least one cell");
            cells = Math.addExact(cells, n);
        }
        for (int n : overallNonzero) {
            if (n < 0 || n > cells) throw new IllegalArgumentException("Invalid overall nonzero cell count");
        }
        checkShape(observed, genes, types, overallNonzero);
        checkShape(permuted, genes, types, overallNonzero);
        var results = new LinkedHashMap<String, double[][]>();
        for (String method : METHODS) {
            double[][] raw = scores(method, observed, overallMean, overallNonzero, cells, float32);
            double[][] shuffled = scores(method, permuted, overallMean, overallNonzero, cells, float32);
            double[][] p = new double[genes][types];
            double[][] ranks = new double[genes][types];
            for (int t = 0; t < types; t++) {
                double[] nullColumn = column(shuffled, t);
                Arrays.sort(nullColumn);
                double[] eligible = new double[genes];
                int count = 0;
                for (int g = 0; g < genes; g++) {
                    double value = raw[g][t];
                    p[g][t] = 1 - bound(nullColumn, genes, value, true) / (genes + 1.0);
                    if (p[g][t] <= 0.05 && value > 0) eligible[count++] = value;
                }

                // Pandas ranks nonmasked scores with average ties. It divides by the largest
                // resulting rank, which can be smaller than the number of eligible genes.
                Arrays.sort(eligible, 0, count);
                double largest = count == 0 ? 0 : averageRank(eligible, count, eligible[count - 1]);
                for (int g = 0; g < genes; g++) {
                    double value = raw[g][t];
                    double rank = p[g][t] <= 0.05 && value > 0 ? averageRank(eligible, count, value) : 0;
                    ranks[g][t] = rank / largest;
                }
            }
            results.put(method + ".esw", raw);
            results.put(method + ".esw_null", shuffled);
            results.put(method + ".pvals", p);
            results.put(method + ".esw_s", ranks);
        }

        double[][] mu = new double[genes][types], sd = new double[genes][types];
        for (String method : METHODS) {
            double[][] ranks = results.get(method + ".esw_s");
            for (int g = 0; g < genes; g++) {
                for (int t = 0; t < types; t++) mu[g][t] += ranks[g][t];
            }
        }
        for (double[] row : mu) {
            for (int t = 0; t < types; t++) row[t] /= METHODS.size();
        }
        for (String method : METHODS) {
            double[][] ranks = results.get(method + ".esw_s");
            for (int g = 0; g < genes; g++) {
                for (int t = 0; t < types; t++) {
                    double delta = ranks[g][t] - mu[g][t];
                    sd[g][t] += delta * delta;
                }
            }
        }
        for (double[] row : sd) {
            for (int t = 0; t < types; t++) row[t] = Math.sqrt(row[t] / METHODS.size());
        }
        results.put("esmu", mu);
        results.put("essd", sd);
        return Collections.unmodifiableMap(results);
    }

    private static void checkShape(Summary s, int genes, int types, int[] overallNonzero) {
        if (s.mean.length != genes || s.variance.length != genes || s.nonzero.length != genes) {
            throw new IllegalArgumentException("CELLEX summary matrices have different gene axes");
        }
        for (int g = 0; g < genes; g++) {
            if (s.mean[g].length != types || s.variance[g].length != types || s.nonzero[g].length != types) {
                throw new IllegalArgumentException("CELLEX summary matrices have different cell-type axes");
            }
            int n = 0;
            for (int t = 0; t < types; t++) {
                int count = s.nonzero[g][t];
                if (count < 0 || count > s.typeSizes[t]) throw new IllegalArgumentException("Invalid within-type nonzero count");
                n += count;
            }
            if (n != overallNonzero[g]) throw new IllegalArgumentException("Overall and within-type nonzero counts differ");
        }
    }

    private static double[][] scores(String method, Summary s, double[] overall, int[] nonzero, int cells, boolean f32) {
        return switch (method) {
            case "det" -> det(s, cells);
            case "ep" -> ep(s.mean, f32);
            case "ges" -> ges(s, overall, nonzero, cells, f32);
            case "nsi" -> nsi(s.mean, f32);
            default -> throw new IllegalArgumentException("Unknown CELLEX estimator: " + method);
        };
    }

    private static double[][] det(Summary s, int cells) {
        int types = s.typeSizes.length;
        double[][] result = new double[s.mean.length][types];
        double[] weighted = new double[types], pooled = new double[types], others = new double[types - 1];
        for (int g = 0; g < result.length; g++) {
            for (int t = 0; t < types; t++) {
                weighted[t] = s.mean[g][t] * s.typeSizes[t];
                double variance = s.variance[g][t];
                pooled[t] = (s.typeSizes[t] - 1) * (Double.isNaN(variance) ? 0 : variance);
            }
            double sd = Math.sqrt(numpySum(pooled, false) / (cells - types));
            for (int t = 0; t < types; t++) {
                System.arraycopy(weighted, 0, others, 0, t);
                System.arraycopy(weighted, t + 1, others, t, types - t - 1);
                // The released function divides the sum of the *other* means by all cells.
                double meanOthers = numpySum(others, false) / cells;
                int n = s.typeSizes[t];
                double se = Math.sqrt(1.0 / n + 1.0 / (cells - n)) * sd;
                result[g][t] = (s.mean[g][t] - meanOthers) / se;
            }
        }
        return result;
    }

    private static double[][] ep(double[][] mean, boolean f32) {
        int types = mean[0].length;
        double[][] result = new double[mean.length][types];
        for (int t = 0; t < types; t++) {
            // The original pandas gene-by-type means are Fortran contiguous.
            double sum = numpySum(column(mean, t), f32);
            for (int g = 0; g < mean.length; g++) result[g][t] = dtype(mean[g][t] / sum, f32);
        }
        for (double[] row : result) {
            double acrossTypes = 0;
            for (double value : row) acrossTypes = dtype(acrossTypes + value, f32);
            double denominator = dtype(acrossTypes + dtype(1e-12, f32), f32);
            for (int t = 0; t < types; t++) row[t] = dtype(row[t] / denominator, f32);
        }
        return result;
    }

    private static double[][] ges(Summary s, double[] overall, int[] overallNonzero, int cells, boolean f32) {
        int types = s.typeSizes.length;
        double[][] result = new double[s.mean.length][types];
        for (int g = 0; g < result.length; g++) {
            double detectedTotal = (overallNonzero[g] / (double) cells) * cells;
            // NumPy 1.x promotes float32 times a positive Python integer to float64 once
            // the integer's legacy scalar type is uint32. The int64 type-size array
            // always promotes the per-type product to float64.
            double totalExpression = dtype(overall[g] * cells, f32 && cells <= 65_535);
            for (int t = 0; t < types; t++) {
                int n = s.typeSizes[t], other = cells - n;
                double fraction = s.nonzero[g][t] / (double) n;
                double fractionOther = (detectedTotal - fraction * n) / other;
                double mean = s.mean[g][t];
                double meanOther = (totalExpression - mean * n) / other;
                double score = ((fraction + 0.01) / (fractionOther + 0.01)) *
                        (dtype(mean + dtype(1e-100, f32), f32) / (meanOther + 1e-100));
                result[g][t] = Math.abs(score) <= TOLERANCE ? 0 : score;
            }
        }
        return result;
    }

    private static double[][] nsi(double[][] mean, boolean f32) {
        int genes = mean.length, types = mean[0].length;
        double[][] result = new double[genes][types];
        double[] fc = new double[genes], sorted = new double[genes];
        for (int t = 0; t < types; t++) {
            for (int j = 0; j < types; j++) {
                if (j == t) continue;
                for (int g = 0; g < genes; g++) {
                    double ratio = dtype(dtype(mean[g][t] + dtype(1e-12, f32), f32)
                            / dtype(mean[g][j] + dtype(1e-12, f32), f32), f32);
                    fc[g] = Math.abs(ratio) <= TOLERANCE || Math.abs(ratio - 1) <= TOLERANCE ? 0 : ratio;
                }
                // SciPy 1.10.1 rankdata defaults to nan_policy="propagate".
                boolean nan = false;
                for (double v : fc) {
                    if (Double.isNaN(v)) { nan = true; break; }
                }
                if (nan) {
                    for (double[] row : result) row[t] = Double.NaN;
                    continue;
                }
                System.arraycopy(fc, 0, sorted, 0, genes);
                Arrays.sort(sorted);
                for (int g = 0; g < genes; g++) {
                    // scipy.stats.rankdata(method="min") - 1 counts strictly smaller values.
                    result[g][t] += bound(sorted, genes, fc[g], false) / (genes - 1.0);
                }
            }
            for (double[] row : result) row[t] /= types - 1;
        }
        return result;
    }

    private static double[] column(double[][] matrix, int type) {
        double[] values = new double[matrix.length];
        for (int i = 0; i < values.length; i++) values[i] = matrix[i][type];
        return values;
    }

    private static int bound(double[] sorted, int size, double value, boolean afterEqual) {
        int left = 0, right = size;
        while (left < right) {
            int middle = (left + right) >>> 1;
            double current = sorted[middle];
            // NumPy sorts NaNs last; positive and negative zero compare equal.
            int cmp = current == value ? 0 : Double.compare(current, value);
            if (cmp < 0 || (afterEqual && cmp == 0)) left = middle + 1;
            else right = middle;
        }
        return left;
    }

    private static double averageRank(double[] sorted, int n, double value) {
        int lower = bound(sorted, n, value, false);
        int upper = bound(sorted, n, value, true);
        return 0.5 * (lower + 1.0 + upper);
    }

    private static double dtype(double value, boolean f32) {
        return f32 ? (float) value : value;
    }

    /** NumPy 1.23.5 buffers 8,192 contiguous elements and pairwise-reduces each buffer. */
    public static double numpySum(double[] values, boolean float32) {
        double sum = 0;
        for (int offset = 0; offset < values.length;) {
            int count = Math.min(NUMPY_REDUCTION_BUFFER, values.length - offset);
            sum = dtype(sum + pairwise(values, offset, count, float32), float32);
            offset += count;
        }
        return sum;
    }

    private static double pairwise(double[] values, int offset, int n, boolean f32) {
        if (n < 8) {
            double sum = -0.0;
            for (int i = 0; i < n; i++) sum = dtype(sum + values[offset + i], f32);
            return sum;
        }
        if (n <= 128) {
            double[] lane = Arrays.copyOfRange(values, offset, offset + 8);
            int i = 8;
            for (; i < n - n % 8; i += 8) {
                for (int j = 0; j < 8; j++) lane[j] = dtype(lane[j] + values[offset+i+j],f32);
            }
            double first = dtype(dtype(lane[0]+lane[1],f32) + dtype(lane[2]+lane[3],f32),f32);
            double last = dtype(dtype(lane[4]+lane[5],f32) + dtype(lane[6]+lane[7],f32),f32);
            double sum = dtype(first + last,f32);
            for (; i < n; i++) sum = dtype(sum + values[offset+i],f32);
            return sum;
        }
        int split = n/2;
        split -= split%8;
        return dtype(pairwise(values,offset,split,f32) + pairwise(values,offset+split,n-split,f32),f32);
    }
}
