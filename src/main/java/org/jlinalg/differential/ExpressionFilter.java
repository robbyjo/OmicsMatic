/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;
import java.util.HashMap;
import java.util.Objects;

/** Count-matrix filtering before technical replicate aggregation. Samples are columns. */
public final class ExpressionFilter {
    private ExpressionFilter() {}

    public enum Rule { filterByExpr, p104, p182, p183, p212, p237 }

    public record Settings(double minCount, double minTotalCount, double largeN, double minProp) {
        public static final Settings DEFAULT = new Settings(10,15,10,0.7);

        public Settings {
            if (!Double.isFinite(minCount) || minCount < 0 || !Double.isFinite(minTotalCount)
                    || minTotalCount < 0 || !Double.isFinite(largeN) || largeN < 0
                    || !(minProp >= 0 && minProp <= 1))
                throw new IllegalArgumentException("Use finite nonnegative thresholds and a proportion in [0,1]");
        }
    }

    public record Decision(double total, int qualifying, boolean coverage, boolean totalPassed) {
        public boolean keep() { return coverage && totalPassed; }
    }

    /** For raw-count rules the CPM cutoff is undefined. The minimum is reported before rounding. */
    public record Result(double[] libraries, double[] leverage, double minimumSamples, double cpmCutoff,
                         Decision[] decisions) {
        public Result {
            libraries = libraries.clone();
            leverage = leverage.clone();
            decisions = decisions.clone();
        }
        @Override public double[] libraries() { return libraries.clone(); }
        @Override public double[] leverage() { return leverage.clone(); }
        @Override public Decision[] decisions() { return decisions.clone(); }
    }

    private static double minimum(int samples, String[] groups, double[] leverage, Settings opts) {
        double size = samples;
        if (groups != null) {
            if (groups.length != samples) throw new IllegalArgumentException("Group length differs from sample count");
            var sizes = new HashMap<String,Integer>();
            for (String group : groups) {
                if (group == null || group.isBlank()) throw new IllegalArgumentException("Empty group");
                sizes.merge(group,1,Integer::sum);
            }
            for (int n : sizes.values()) size = Math.min(size,n);
        } else if (leverage.length != 0) {
            size = 1 / Arrays.stream(leverage).max().orElseThrow();
            if (!Double.isFinite(size) || size <= 0) throw new IllegalArgumentException("Invalid leverage");
        }
        if (size > opts.largeN()) size = opts.largeN() + (size - opts.largeN()) * opts.minProp();
        return size;
    }

    private static double median(double[] sizes) {
        var a = sizes.clone();
        Arrays.sort(a);
        int mid = a.length / 2;
        if (a.length % 2 == 1) return a[mid];
        double sum = a[mid-1]+a[mid];
        return Double.isFinite(sum) ? sum/2 : a[mid-1]/2+a[mid]/2;
    }

    /**
     * edgeR 4.10.7 filterByExpr.default or one literal published detection rule.
     * Supply effective library sizes explicitly for pre-normalized libraries.
     * A design has one row per sample. P183 requires a matched TPM matrix.
     */
    public static Result filter(double[][] counts, Rule rule, Settings opts, double[] libraries,
                                String[] groups, double[][] design, double[][] tpm) {
        Objects.requireNonNull(rule);
        Objects.requireNonNull(opts);
        int n = EdgeRNormalization.dimensions(counts,libraries);
        if (counts.length == 0) throw new IllegalArgumentException("Empty count matrix");
        if (groups != null && design != null) throw new IllegalArgumentException("Choose groups or design");
        if (rule != Rule.filterByExpr && (groups != null || design != null || !opts.equals(Settings.DEFAULT)))
            throw new IllegalArgumentException("Groups, design and edgeR settings apply to filterByExpr only");
        if (design != null && design.length != n) throw new IllegalArgumentException("Design and samples differ");
        if ((rule == Rule.p183) != (tpm != null)) throw new IllegalArgumentException("Only p183 requires TPM");
        if (tpm != null && (tpm.length != counts.length || EdgeRNormalization.dimensions(tpm,null) != n))
            throw new IllegalArgumentException("TPM and count dimensions differ");
        boolean cpm = rule == Rule.filterByExpr || rule == Rule.p237;
        if (!cpm && libraries != null) throw new IllegalArgumentException("Library sizes require a CPM rule");
        double[] sizes = EdgeRNormalization.libraries(counts,libraries,n);
        if (cpm) for (double v : sizes) if (v <= 0)
            throw new IllegalArgumentException("CPM requires a positive library size for every sample");
        double[] hat = design == null ? new double[0] : ExpressionLeverage.hat(design);
        double min = switch (rule) {
            case filterByExpr -> minimum(n,groups,hat,opts);
            case p104 -> 2.0*n/5;
            case p182 -> 158;
            case p183 -> n/5.0;
            // P212 drops genes below 5 in AT LEAST one quarter, including exact ties.
            case p212 -> Math.floor(3.0*n/4)+1;
            case p237 -> n/4.0;
        };
        double cutoff = switch (rule) {
            case filterByExpr -> opts.minCount()/median(sizes)*1e6;
            case p237 -> 2;
            default -> Double.NaN;
        };
        if (cpm && !Double.isFinite(cutoff)) throw new IllegalArgumentException("Nonfinite CPM cutoff");
        Decision[] out = new Decision[counts.length];
        for (int i=0; i<counts.length; i++) {
            double[] row = counts[i];
            int pass = 0;
            for (int j=0; j<n; j++) {
                double x = row[j];
                boolean found = switch (rule) {
                    case filterByExpr, p237 -> {
                        double value = x*1e6/sizes[j];
                        if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite CPM");
                        yield value >= cutoff;
                    }
                    case p104, p212 -> x >= 5;
                    case p182 -> x >= 10;
                    case p183 -> x > 6 && tpm[i][j] > 0.1;
                };
                if (found) pass++;
            }
            double total = EdgeRNormalization.sum(row,n);
            if (!Double.isFinite(total)) throw new IllegalArgumentException("Nonfinite total count");
            double tol = rule == Rule.filterByExpr ? 1e-14 : 0;
            out[i] = new Decision(total,pass,pass >= min-tol,rule != Rule.filterByExpr || total >= opts.minTotalCount()-tol);
        }
        return new Result(sizes,hat,min,cutoff,out);
    }

    /** Matrix sumTechReps.default for one feature. The caller assigns columns in first-seen order. */
    public static double[] sumTechReps(double[] row, int[] destination, int groups) {
        if (row.length != destination.length || groups <= 0 || groups > row.length)
            throw new IllegalArgumentException("Check replicate dimensions");
        double[] result = new double[groups];
        for (int j=0; j<row.length; j++) {
            int index = destination[j];
            if (index < 0 || index >= groups || row[j] < 0 || !Double.isFinite(row[j]))
                throw new IllegalArgumentException("Invalid replicate index or count");
            result[index] += row[j];
            if (!Double.isFinite(result[index])) throw new IllegalArgumentException("Replicate sum overflow");
        }
        return result;
    }
}
