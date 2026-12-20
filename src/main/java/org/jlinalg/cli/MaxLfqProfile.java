/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.CholeskyDecomposition;

/** Cox et al. (2014), equations 3 and 5, for one protein's aggregated peptide species. */
final class MaxLfqProfile {
    private MaxLfqProfile() {}

    private static final double LOG_2 = Math.log(2);

    /** Indices are zero-based. Weight mixes log ratios in Eq. 5 only. Every edge has unit weight in Eq. 3. */
    record Edge(int left, int right, int shared, double medianLog2, double weight, double log2Ratio) {}
    record Result(double[] intensities, int[] component, List<Edge> edges, double residual) {}

    static Result fit(List<double[]> normalized, double[] rawTotals, int minimum, boolean stabilize)
            throws IOException {
        return fit(normalized, rawTotals, minimum, stabilize, null);
    }

    /**
     * Each row is one species, each column one sample. A zero denotes a missing intensity.
     * With an MS/MS mask, require direct identification on at least one side of each shared species.
     * Isolates have zero intensity and component zero. Between-component ratios are unidentified,
     * so conserve each nontrivial component's own raw sum, excluding all isolates.
     */
    static Result fit(List<double[]> normalized, double[] rawTotals, int minimum, boolean stabilize,
                      List<boolean[]> msms) throws IOException {
        if (minimum < 1 || normalized == null || rawTotals == null || rawTotals.length == 0)
            throw new IOException("Supply at least one sample and a positive minimum LFQ ratio count");
        int n = rawTotals.length, features = normalized.size();
        if (msms != null && msms.size() != features)
            throw new IOException("Check the MS/MS identification row count");
        int[] count = new int[n];
        double[] maximum = new double[n];
        double[][] logs = new double[features][];
        boolean[][] direct = msms == null ? null : msms.toArray(boolean[][]::new);
        int row = 0;
        for (double[] values : normalized) {
            if (values == null || values.length != n ||
                    direct != null && (direct[row] == null || direct[row].length != n))
                throw new IOException("Check peptide intensity and MS/MS sample dimensions");
            logs[row] = new double[n];
            for (int j = 0; j < n; j++) {
                double value = values[j];
                if (!Double.isFinite(value) || value < 0)
                    throw new IOException("Supply finite, nonnegative peptide intensities");
                if (value > 0) {
                    maximum[j] = Math.max(maximum[j], value);
                    count[j]++;
                    logs[row][j] = Math.log(value) / LOG_2;
                } else logs[row][j] = Double.NEGATIVE_INFINITY;
            }
            row++;
        }
        for (int j = 0; j < n; j++) {
            if (!Double.isFinite(rawTotals[j]) || rawTotals[j] < 0 ||
                    (count[j] > 0) != (rawTotals[j] > 0))
                throw new IOException("Check raw protein totals and normalized signal presence per sample");
        }
        double[] logTotals = new double[n];
        if (stabilize) {
            // Scale before summing. Finite individual intensities can have a sum larger than Double.MAX_VALUE.
            for (double[] values : normalized)
                for (int j = 0; j < n; j++)
                    if (values[j] > 0) logTotals[j] += values[j] / maximum[j];
            for (int j = 0; j < n; j++)
                if (count[j] > 0) logTotals[j] = (Math.log(maximum[j]) + Math.log(logTotals[j])) / LOG_2;
        }

        List<Edge> edges = new ArrayList<>();
        int[] parent = new int[n];
        Arrays.fill(parent, -1);
        double[] shared = new double[features];
        for (int i = 0; i < n; i++) {
            if (count[i] < minimum) continue;
            for (int j = i + 1; j < n; j++) {
                if (count[j] < minimum) continue;
                int k = 0;
                for (int f = 0; f < features; f++) {
                    if (Double.isFinite(logs[f][i]) && Double.isFinite(logs[f][j])
                            && (direct == null || direct[f][i] || direct[f][j]))
                        shared[k++] = logs[f][i] - logs[f][j];
                }
                if (k < minimum) continue;
                Arrays.sort(shared, 0, k);
                double median = (k & 1) == 1 ? shared[k / 2] : (shared[k / 2 - 1] + shared[k / 2]) * 0.5;
                double x = (double) Math.max(count[i], count[j]) / k;
                double weight = stabilize ? Math.max(0, Math.min(1, (x - 2.5) / 2.5)) : 0;
                double ratio = (1 - weight) * median + weight * (logTotals[i] - logTotals[j]);
                edges.add(new Edge(i, j, k, median, weight, ratio));
                int a = root(parent, i), b = root(parent, j);
                parent[Math.max(a, b)] = Math.min(a, b);
            }
        }

        int[] component = new int[n], index = new int[n];
        List<List<Integer>> members = new ArrayList<>();
        List<List<Edge>> groups = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            if (parent[i] < 0) continue;
            int first = root(parent, i);
            if (first == i) {
                members.add(new ArrayList<>());
                groups.add(new ArrayList<>());
                component[first] = members.size();
            }
            component[i] = component[first];
            List<Integer> group = members.get(component[i] - 1);
            index[i] = group.size();
            group.add(i);
        }
        for (Edge edge : edges) groups.get(component[edge.left] - 1).add(edge);
        double[] intensities = new double[n];
        double squared = 0;
        for (int g = 0; g < groups.size(); g++) {
            List<Integer> samples = members.get(g);
            double[] fitted = solve(samples.size(), index, groups.get(g));
            for (Edge edge : groups.get(g)) {
                double error = fitted[index[edge.left]] - fitted[index[edge.right]] - edge.log2Ratio;
                squared += error * error;
            }
            rescale(samples, rawTotals, fitted, intensities);
        }
        return new Result(intensities, component, List.copyOf(edges),
                edges.isEmpty() ? 0 : Math.sqrt(squared / edges.size()));
    }

    private static int root(int[] parent, int i) {
        if (parent[i] == -1) parent[i] = i;
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }

    private static double[] solve(int n, int[] index, List<Edge> edges) throws IOException {
        // In a complete graph L = nI - 11'. On the centered subspace the solution is simply b / n.
        boolean complete = edges.size() == (long) n * (n - 1) / 2;
        int m = n - 1;
        double[] rhs = new double[n];
        double[][] laplacian = complete ? null : new double[m][m];
        for (Edge edge : edges) {
            int a = index[edge.left], b = index[edge.right];
            rhs[a] += edge.log2Ratio;
            rhs[b] -= edge.log2Ratio;
            if (!complete) {
                // Fix the last log abundance to zero. Connectivity makes this principal minor positive definite.
                if (a < m) laplacian[a][a]++;
                if (b < m) laplacian[b][b]++;
                if (a < m && b < m) {
                    laplacian[a][b]--;
                    laplacian[b][a]--;
                }
            }
        }
        if (complete) {
            for (int i = 0; i < n; i++) rhs[i] /= n;
            return rhs;
        }
        try {
            var solver = new CholeskyDecomposition(new Array2DRowRealMatrix(laplacian, false)).getSolver();
            return Arrays.copyOf(solver.solve(new ArrayRealVector(rhs, 0, m)).toArray(), n);
        } catch (IllegalArgumentException e) {
            throw new IOException("Could not fit the LFQ ratio component. Check its shared features.", e);
        }
    }

    private static void rescale(List<Integer> samples, double[] rawTotals, double[] fitted, double[] result)
            throws IOException {
        double top = Double.NEGATIVE_INFINITY, largest = 0;
        for (int i = 0; i < fitted.length; i++) {
            top = Math.max(top, fitted[i]);
            largest = Math.max(largest, rawTotals[samples.get(i)]);
        }
        double total = 0, denominator = 0;
        for (int i = 0; i < fitted.length; i++) {
            total += rawTotals[samples.get(i)] / largest;
            denominator += Math.pow(2, fitted[i] - top);
        }
        double peak = largest * (total / denominator);
        for (int i = 0; i < fitted.length; i++) {
            // Apply the integer exponent last to avoid losing a representable result to ratio underflow.
            double delta = fitted[i] - top;
            int exponent = (int) Math.ceil(delta);
            double value = Math.scalb(peak * Math.pow(2, delta - exponent), exponent);
            if (!Double.isFinite(value) || value <= 0)
                throw new IOException("LFQ abundance outside the positive floating-point range. Check intensity units.");
            result[samples.get(i)] = value;
        }
    }
}
