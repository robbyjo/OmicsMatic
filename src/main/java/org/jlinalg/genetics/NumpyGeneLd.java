/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import org.jlinalg.omics.CellexStatistics;

/** Counted-allele frequencies and signed correlations between unphased diploid dosages. */
public final class NumpyGeneLd {
    public enum Missing { PROPAGATE, MEAN, ERROR }

    /** Called counts precede imputation. An undefined correlation is NaN, including on the diagonal. */
    public record Result(double[] frequency, double[] maf, int[] called, double[][] ld, int[] ldCalled,
                         boolean[] identityCompleted) {}

    private NumpyGeneLd() {}

    /**
     * Columns are variants and each element is the dosage of the same counted allele across samples.
     * Frequencies use all samples. An optional mask selects only the LD cohort; its own observed
     * means supply imputations under MEAN. Identity completion is limited to observed boundary-fixed
     * columns in this subset with demonstrable variation in the full cohort.
     */
    public static Result compute(double[][] columns, boolean[] ldSamples, Missing missing, boolean absentIdentity) {
        if (columns == null || columns.length == 0 || columns[0] == null || missing == null) {
            throw new IllegalArgumentException("Supply at least one dosage column and a missing-value policy");
        }
        int n = columns[0].length;
        if (ldSamples != null && ldSamples.length != n) {
            throw new IllegalArgumentException("LD sample mask must match the number of genotype samples");
        }
        int[] selected = selectedIndices(ldSamples);
        int size = columns.length;
        double[] frequency = new double[size], maf = new double[size];
        int[] called = new int[size], ldCalled = new int[size];
        boolean[] completed = new boolean[size];
        Normalized[] vectors = new Normalized[size];
        for (int j = 0; j < size; j++) {
            double[] column = columns[j];
            if (column == null || column.length != n) {
                throw new IllegalArgumentException("Dosage column " + (j + 1) + " has the wrong sample count");
            }
            Summary full = summarize(column, missing, j);
            called[j] = full.count();
            frequency[j] = full.mean() / 2;
            maf[j] = Math.min(frequency[j], 1 - frequency[j]);

            double[] subset = column;
            Summary local = full;
            if (selected != null) {
                subset = new double[selected.length];
                for (int i = 0; i < selected.length; i++) subset[i] = column[selected[i]];
                local = summarize(subset, missing, j);
            }
            ldCalled[j] = local.count();
            if (subset.length < 2 || !Double.isFinite(local.mean())) continue;
            if (local.min() < local.max()) {
                vectors[j] = normalize(subset, local);
            } else {
                completed[j] = absentIdentity && full.min() < full.max()
                        && (local.min() == 0 || local.min() == 2);
            }
        }
        double[][] ld = new double[size][size];
        int ldN = selected == null ? n : selected.length;
        for (int j = 0; j < size; j++) {
            boolean defined = vectors[j] != null || completed[j];
            ld[j][j] = defined ? 1 : Double.NaN;
            for (int k = 0; k < j; k++) {
                double r = Double.NaN;
                if (defined && (vectors[k] != null || completed[k])) {
                    r = completed[j] || completed[k] ? 0 : dot(vectors[j], vectors[k], ldN);
                }
                ld[j][k] = ld[k][j] = r;
            }
        }
        return new Result(frequency, maf, called, ld, ldCalled, completed);
    }

    /** Null also represents a supplied all-true mask. */
    private static int[] selectedIndices(boolean[] mask) {
        if (mask == null) return null;
        int count = 0;
        for (boolean selected : mask) if (selected) count++;
        if (count == mask.length) return null;
        int[] indices = new int[count];
        int k = 0;
        for (int i = 0; i < mask.length; i++) if (mask[i]) indices[k++] = i;
        return indices;
    }

    private record Summary(int count, double mean, double min, double max, int zeros, int twos) {}

    private static Summary summarize(double[] values, Missing missing, int column) {
        int count = 0, zeros = 0, twos = 0;
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < values.length; i++) {
            double x = values[i];
            if (Double.isNaN(x) && missing != Missing.ERROR) continue;
            if (!Double.isFinite(x) || x < 0 || x > 2) {
                throw new IllegalArgumentException("Invalid diploid dosage at variant " + (column + 1)
                        + ", sample " + (i + 1) + ". Use values in [0,2] and check the missing-value policy");
            }
            count++;
            if (x == 0) zeros++;
            if (x == 2) twos++;
            min = Math.min(min, x);
            max = Math.max(max, x);
        }
        double mean = Double.NaN;
        if (count > 0 && (count == values.length || missing == Missing.MEAN)) {
            double[] addends = values;
            if (count < values.length) {
                addends = values.clone();
                for (int i = 0; i < addends.length; i++) if (Double.isNaN(addends[i])) addends[i] = 0;
            }
            mean = CellexStatistics.numpySum(addends, false) / count;
        }
        return new Summary(count, mean, min, max, zeros, twos);
    }

    /**
     * For a sparse unit vector, values are changes from a common baseline at the supplied indices.
     * For a dense unit vector, indices is null and values holds the entire normalized column.
     * Sum is the sum of the stored values in either representation.
     */
    private record Normalized(int[] indices, double[] values, double baseline, double sum) {}

    private static Normalized normalize(double[] column, Summary summary) {
        double mean = summary.mean();
        // Scale before squaring so a representable small dosage range retains its variance.
        double scale = Math.max(summary.max() - mean, mean - summary.min());
        int common = Math.max(summary.zeros(), summary.twos());
        int exceptions = column.length - common;
        boolean sparse = exceptions <= column.length / 8;
        double boundary = summary.zeros() >= summary.twos() ? 0 : 2;
        double baseline = sparse ? (boundary - mean) / scale : 0;
        double[] values = new double[sparse ? exceptions : column.length];
        int[] indices = sparse ? new int[exceptions] : null;
        double sumSquares = sparse ? common * baseline * baseline : 0;
        int stored = 0;
        for (int i = 0; i < column.length; i++) {
            double dosage = column[i];
            if (sparse && dosage == boundary) continue;
            double centered = Double.isNaN(dosage) ? 0 : (dosage - mean) / scale;
            sumSquares = Math.fma(centered, centered, sumSquares);
            values[stored] = centered - baseline;
            if (sparse) indices[stored] = i;
            stored++;
        }
        double norm = Math.sqrt(sumSquares);
        for (int i = 0; i < values.length; i++) values[i] /= norm;
        return new Normalized(indices, values, baseline / norm, CellexStatistics.numpySum(values, false));
    }

    private static double dot(Normalized x, Normalized y, int n) {
        if (x.indices() == null && y.indices() != null) return dot(y, x, n);
        double sum = 0;
        if (x.indices() == null) {
            for (int i = 0; i < n; i++) sum = Math.fma(x.values()[i], y.values()[i], sum);
        } else if (y.indices() == null) {
            sum = x.baseline() * y.sum();
            for (int i = 0; i < x.indices().length; i++) {
                sum = Math.fma(x.values()[i], y.values()[x.indices()[i]], sum);
            }
        } else {
            sum = n * x.baseline() * y.baseline() + x.baseline() * y.sum() + y.baseline() * x.sum();
            int i = 0, k = 0;
            while (i < x.indices().length && k < y.indices().length) {
                if (x.indices()[i] < y.indices()[k]) i++;
                else if (x.indices()[i] > y.indices()[k]) k++;
                else {
                    sum = Math.fma(x.values()[i++], y.values()[k++], sum);
                }
            }
        }
        return Math.max(-1, Math.min(1, sum));
    }
}
