/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import jdistlib.F;
import org.jlinalg.omics.CellexStatistics;
import org.jlinalg.omics.CellexStatistics.Summary;

/** Preprocess one complete gene row at a time, keeping both annotation summaries aligned. */
final class CellexExpression {
    record Options(boolean float32, boolean normalize, boolean anova, boolean removeNonExpressed) {}
    record Results(List<String> genes, List<String> types, Map<String,double[][]> tables, int unexpressed, int anovaExcluded) {}
    private CellexExpression() {}

    static Results calculate(Path matrix, CellexCounts.Axes axes, Options options) throws IOException {
        var counts = CellexCounts.read(matrix,axes);
        int cells = axes.labels().length, types = axes.types().size();
        boolean single = options.float32();
        double[] row = new double[cells];
        double[] totals = options.normalize() ? libraryTotals(counts,cells,options) : null;
        int[] labels = axes.labels(), permuted = CellexStatistics.permuteLabels(labels);
        int[] sizes = new int[types];
        for (int g : labels) sizes[g]++;
        List<String> genes = new ArrayList<>();
        List<Group> real = new ArrayList<>(), nul = new ArrayList<>();
        var means = new double[axes.genes().size()];
        var detected = new int[means.length];
        int unexpressed = 0, anovaExcluded = 0;
        double firstContiguousMean = 0;
        for (int r = 0; r < counts.columns().length; r++) {
            Arrays.fill(row,0);
            for (int i = 0; i < counts.columns()[r].length; i++) row[counts.columns()[r][i]] += counts.values()[r][i];
            int nonzero = 0;
            boolean expressed = false;
            double total = 0;
            for (int c = 0; c < cells; c++) {
                double x = cast(row[c],single);
                if (!Double.isFinite(x)) throw new IOException("Count exceeds requested dtype in " + axes.genes().get(r));
                expressed |= x != 0;
                if (x != 0 && options.normalize()) {
                    double scaled = cast(cast(x / totals[c],single) * 10000, single);
                    x = cast(Math.log(cast(scaled + 1,single)),single);
                }
                row[c] = x;
                total = cast(total + x,single);
                if (x != 0) nonzero++;
            }
            if (options.removeNonExpressed() && !expressed) { unexpressed++; continue; }
            Group observed = summarize(row,labels,sizes,single);
            if (options.anova() && !passesAnova(observed,sizes,cells)) { anovaExcluded++; continue; }
            detected[genes.size()] = nonzero;
            // The upstream table is column-major, so the overall cell-axis mean is strided.
            if (genes.isEmpty()) firstContiguousMean = cast(CellexStatistics.numpySum(row,single) / cells,single);
            means[genes.size()] = cast(total / cells,single);
            genes.add(axes.genes().get(r));
            real.add(observed);
            nul.add(summarize(row,permuted,sizes,single));
        }
        if (genes.isEmpty()) throw new IOException("No gene survived the specified preprocessing. Check counts, labels and ANOVA setting.");
        if (genes.size() == 1) means[0] = firstContiguousMean;
        var metrics = CellexStatistics.compute(summary(real,sizes),summary(nul,sizes),
                Arrays.copyOf(means,genes.size()),Arrays.copyOf(detected,genes.size()),single);
        return new Results(genes,axes.types(),metrics,unexpressed,anovaExcluded);
    }

    private record Group(double[] mean,double[] variance,int[] nonzero) {}

    private static Summary summary(List<Group> rows,int[] sizes) {
        return new Summary(rows.stream().map(Group::mean).toArray(double[][]::new),
                rows.stream().map(Group::variance).toArray(double[][]::new),
                rows.stream().map(Group::nonzero).toArray(int[][]::new),sizes);
    }

    private static double cast(double x,boolean single) { return single ? (float)x : x; }

    private static Group summarize(double[] row,int[] labels,int[] sizes,boolean single) {
        int n = sizes.length;
        double[] sum = new double[n], compensation = new double[n], mean = new double[n], variance = new double[n];
        int[] seen = new int[n], positive = new int[n];
        for (int c = 0; c < row.length; c++) {
            int g = labels[c];
            double value = row[c];
            if (value != 0) positive[g]++;
            double y = cast(value - compensation[g],single);
            double t = cast(sum[g] + y,single);
            compensation[g] = cast(cast(t - sum[g],single) - y,single);
            sum[g] = t;
            double delta = cast(value - mean[g],single);
            mean[g] = cast(mean[g] + cast(delta / ++seen[g],single),single);
            variance[g] = cast(variance[g] + cast(cast(value - mean[g],single) * delta,single),single);
        }
        for (int g = 0; g < n; g++) {
            sum[g] = cast(sum[g] / sizes[g],single);
            variance[g] = sizes[g] > 1 ? cast(variance[g] / (sizes[g]-1),single) : Double.NaN;
        }
        return new Group(sum,variance,positive);
    }

    private static boolean passesAnova(Group observed,int[] sizes,int cells) {
        int k = sizes.length;
        if (cells <= k) return false;
        double mean = 0, between = 0, within = 0;
        for (int g = 0; g < k; g++) mean += sizes[g] * observed.mean()[g];
        mean /= cells;
        for (int g = 0; g < k; g++) {
            double delta = observed.mean()[g] - mean;
            between += sizes[g] * delta * delta;
            if (sizes[g] > 1) within += (sizes[g]-1) * observed.variance()[g];
        }
        if (within == 0) return between > 0;
        return F.cumulative((between/(k-1))/(within/(cells-k)),k-1,cells-k,false,false) < 0.00001;
    }

    // Integer column totals within the exact range have the same result under any summation order.
    // For other columns reconstruct the original contiguous axis, including its implicit zeros.
    private static double[] libraryTotals(CellexCounts.Matrix counts,int cells,Options options) throws IOException {
        boolean single = options.float32();
        double exactLimit = single ? 16_777_216.0 : 9_007_199_254_740_992.0;
        double[] row = new double[cells], totals = new double[cells];
        int[] positives = new int[cells], index = new int[counts.columns().length];
        boolean[] precise = new boolean[cells];
        Arrays.fill(precise,true);
        int retained = 0;
        for (int r = 0; r < index.length; r++) {
            for (int j = 0; j < counts.columns()[r].length; j++) row[counts.columns()[r][j]] += counts.values()[r][j];
            boolean expressed = false;
            for (int c : counts.columns()[r]) {
                double x = cast(row[c],single);
                row[c] = 0;
                if (x == 0) continue;
                expressed = true;
                totals[c] += x;
                positives[c]++;
                if (x != Math.rint(x) || totals[c] > exactLimit) precise[c] = false;
            }
            index[r] = expressed || !options.removeNonExpressed() ? retained++ : -1;
        }
        int[][] specialRows = new int[cells][];
        double[][] specialValues = new double[cells][];
        boolean any = false;
        for (int c = 0; c < cells; c++) {
            if (!precise[c]) {
                any = true;
                specialRows[c] = new int[positives[c]];
                specialValues[c] = new double[positives[c]];
            }
        }
        if (any) {
            int[] filled = new int[cells];
            for (int r = 0; r < index.length; r++) {
                if (index[r] < 0) continue;
                for (int j = 0; j < counts.columns()[r].length; j++) {
                    int c = counts.columns()[r][j];
                    if (!precise[c]) row[c] += counts.values()[r][j];
                }
                for (int c : counts.columns()[r]) {
                    double x = cast(row[c],single);
                    row[c] = 0;
                    if (x != 0) {
                        int at = filled[c]++;
                        specialRows[c][at] = index[r];
                        specialValues[c][at] = x;
                    }
                }
            }
            double[] column = new double[retained];
            for (int c = 0; c < cells; c++) {
                if (precise[c]) continue;
                for (int j = 0; j < filled[c]; j++) column[specialRows[c][j]] = specialValues[c][j];
                totals[c] = CellexStatistics.numpySum(column,single);
                for (int g : specialRows[c]) column[g] = 0;
            }
        }
        for (double total : totals) {
            if (!(total > 0) || !Double.isFinite(total)) {
                throw new IOException("Zero or overflowing library total. Check counts or use --engine original for its missing-value behavior.");
            }
        }
        return totals;
    }
}
