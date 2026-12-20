/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;
import java.util.concurrent.CancellationException;
import org.jlinalg.mrpresso.MrPressoRandom;

/**
 * Single-layer Seurat 5.6.0 AddModuleScore for an explicit, complete feature pool.
 * Follows satijalab/seurat 75dfa8603befe31505e6287d32dc86c607732bd6,
 * R/utilities.R, with k=FALSE, search=FALSE and R's Mersenne-Twister,
 * Inversion and Rejection settings. The caller supplies expression on the
 * scale being scored. No transformation or gene-name matching is performed.
 */
public final class SeuratModuleScore {
    private SeuratModuleScore() {}

    /** Zero-based controls in draw order after deduplication, and one-based bins in input gene order. */
    public record Plan(int[][] controls, int[] bins) {
        public Plan {
            controls = copy(controls);
            bins = bins.clone();
        }
        @Override public int[][] controls() { return copy(controls); }
        @Override public int[] bins() { return bins.clone(); }
    }

    /** Module-by-cell scores and the corresponding control plan. */
    public record Result(double[][] scores, int[][] controls, int[] bins) {
        public Result {
            scores = copy(scores);
            controls = copy(controls);
            bins = bins.clone();
        }
        @Override public double[][] scores() { return copy(scores); }
        @Override public int[][] controls() { return copy(controls); }
        @Override public int[] bins() { return bins.clone(); }
    }

    /**
     * Plan a streamed analysis from gene means over all cells, including zeros.
     * Supply the entire pool in assay order and each module in requested order.
     * All indices are zero-based. Repeated genes within a module have the same
     * first-occurrence semantics as Seurat's intersection with assay row names.
     */
    public static Plan plan(double[] geneMeans, int[][] features, int bins, int ctrl, int seed) {
        require(geneMeans != null, "Supply the complete vector of expression means");
        return select(geneMeans, modules(features, geneMeans.length), bins, ctrl, seed);
    }

    /**
     * Score genes-by-cells expression using the reduction order of a Matrix
     * dgCMatrix. Each score is the unweighted mean over distinct module genes
     * minus the unweighted mean over distinct controls. A gene may be both.
     */
    public static Result score(double[][] expression, int[][] features, int bins, int ctrl, int seed) {
        require(expression != null && expression.length >= 2 && expression[0] != null,
                "Supply at least two expression rows");
        int cells = expression[0].length;
        require(cells >= 2, "Supply at least two cells to keep the Seurat assay two-dimensional");
        int[][] modules = modules(features, expression.length);
        double[] means = new double[expression.length];
        for (int g = 0; g < means.length; g++) {
            interrupted();
            double[] row = expression[g];
            require(row != null && row.length == cells, "Supply a rectangular genes-by-cells matrix");
            double sum = 0;
            for (double value : row) {
                require(Double.isFinite(value), "Supply finite expression for every gene and cell");
                sum += value;
            }
            means[g] = sum / cells;
        }
        Plan plan = select(means, modules, bins, ctrl, seed);
        double[][] scores = new double[modules.length][cells];
        for (int m = 0; m < modules.length; m++) {
            double[] featureSums = scores[m];
            double[] controlSums = new double[cells];
            addRows(expression, modules[m], featureSums);
            addRows(expression, plan.controls[m], controlSums);
            for (int c = 0; c < cells; c++) {
                featureSums[c] = featureSums[c] / modules[m].length
                        - controlSums[c] / plan.controls[m].length;
                if (!Double.isFinite(featureSums[c]))
                    throw new ArithmeticException("Nonfinite module score. Check the supplied expression scale");
            }
        }
        return new Result(scores, plan.controls, plan.bins);
    }

    private static void addRows(double[][] expression, int[] indices, double[] sums) {
        for (int g : indices) {
            interrupted();
            double[] row = expression[g];
            for (int c = 0; c < sums.length; c++) sums[c] += row[c];
        }
    }

    private static int[][] modules(int[][] features, int genes) {
        require(features != null && features.length != 0, "Supply one or more nonempty feature lists");
        int[] seen = new int[genes];
        int[][] result = new int[features.length][];
        for (int m = 0; m < features.length; m++) {
            int[] source = features[m];
            require(source != null && source.length > 0, "Each module needs at least one supplied gene");
            int[] ids = new int[Math.min(genes, source.length)];
            int used = 0;
            for (int g : source) {
                require(g >= 0 && g < genes, "Every module gene must be present in the supplied pool");
                if (seen[g] != m + 1) {
                    seen[g] = m + 1;
                    ids[used++] = g;
                }
            }
            result[m] = Arrays.copyOf(ids, used);
        }
        return result;
    }

    private static Plan select(double[] means, int[][] modules, int bins, int ctrl, int seed) {
        int n = means.length;
        require(n >= 2 && bins >= 1 && bins <= n, "Provide a complete pool and 1 to pool-size expression bins");
        require(ctrl > 0, "Specify a positive number of controls per module gene");
        interrupted();
        MrPressoRandom rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        Integer[] order = new Integer[n];
        for (int g = 0; g < n; g++) {
            require(Double.isFinite(means[g]), "Supply finite gene means and check expression sums for overflow");
            order[g] = g;
        }
        // The stable sort also treats the two representations of zero as a tie.
        Arrays.sort(order, (a, b) -> means[a] == means[b] ? 0 : Double.compare(means[a], means[b]));
        double[] perturbed = new double[n];
        for (int i = 0; i < n; i++) {
            if ((i & 4095) == 0) interrupted();
            perturbed[i] = means[order[i]] + rng.standardNormal() / 1e30;
        }
        double[] breaks = quantileBreaks(perturbed, bins);
        int[] codes = new int[n];
        int[] sizes = new int[bins];
        for (int i = 0; i < n; i++) {
            int code = bin(perturbed[i], breaks);
            codes[order[i]] = code;
            sizes[code - 1]++;
        }
        // Sampling uses the mean-sorted vector, not its jittered rank order.
        int[][] pools = new int[bins][];
        for (int b = 0; b < bins; b++) pools[b] = new int[sizes[b]];
        Arrays.fill(sizes, 0);
        for (int g : order) {
            int b = codes[g] - 1;
            pools[b][sizes[b]++] = g;
        }
        int[][] controls = new int[modules.length][];
        int[] seen = new int[n], selected = new int[n];
        for (int m = 0; m < modules.length; m++) {
            int count = 0;
            for (int target : modules[m]) {
                interrupted();
                int[] pool = pools[codes[target] - 1];
                if (pool.length < 2 || pool.length < ctrl)
                    throw new IllegalArgumentException("Expression bin " + codes[target] + " contains "
                            + pool.length + " genes. Supply more pool genes or reduce the number of bins. "
                            + "Each sampled bin needs at least two genes and enough for ctrl without replacement");
                if (pool.length > 2_000_000)
                    throw new IllegalArgumentException("R-compatible sampling supports at most 2000000 genes per bin");
                // Independent sample without replacement for each target. Previously
                // selected controls still participate in the next target's draw.
                for (int index : rng.sampleWithoutReplacement(pool.length, ctrl)) {
                    int gene = pool[index];
                    if (seen[gene] != m + 1) {
                        seen[gene] = m + 1;
                        selected[count++] = gene;
                    }
                }
            }
            if (count < 2)
                throw new IllegalArgumentException("A module has only one distinct control. Supply enough genes "
                        + "and request at least two controls to preserve the Seurat control matrix dimensions");
            controls[m] = Arrays.copyOf(selected, count);
        }
        return new Plan(controls, codes);
    }

    /** ggplot2 cut_number uses R type-7 quantiles at seq(0, 1, length.out=bins+1). */
    private static double[] quantileBreaks(double[] values, int bins) {
        double[] sorted = values.clone();
        Arrays.sort(sorted);
        double[] breaks = new double[bins + 1];
        breaks[0] = sorted[0];
        breaks[bins] = sorted[sorted.length - 1];
        double step = 1.0 / bins;
        for (int i = 1; i < bins; i++) {
            double index = 1.0 + (sorted.length - 1) * (i * step);
            int lo = (int) index;
            double h = index - lo;
            double left = sorted[lo - 1];
            breaks[i] = h == 0 || left == sorted[lo] ? left : (1 - h) * left + h * sorted[lo];
        }
        for (int i = 1; i <= bins; i++)
            require(breaks[i] > breaks[i - 1], "Repeated expression quantile boundaries. "
                    + "Check the pool and use fewer bins or supply more distinct expression values");
        return breaks;
    }

    /** Left-closed, right-open intervals, including the global maximum in the last bin. */
    private static int bin(double value, double[] breaks) {
        int low = 1, high = breaks.length - 1;
        while (low < high) {
            int mid = (low + high) >>> 1;
            if (value < breaks[mid]) high = mid;
            else low = mid + 1;
        }
        return low;
    }

    private static void interrupted() {
        if (Thread.currentThread().isInterrupted()) throw new CancellationException("Module scoring interrupted");
    }

    private static void require(boolean valid, String message) {
        if (!valid) throw new IllegalArgumentException(message);
    }

    private static int[][] copy(int[][] x) {
        return Arrays.stream(x).map(int[]::clone).toArray(int[][]::new);
    }

    private static double[][] copy(double[][] x) {
        return Arrays.stream(x).map(double[]::clone).toArray(double[][]::new);
    }
}
