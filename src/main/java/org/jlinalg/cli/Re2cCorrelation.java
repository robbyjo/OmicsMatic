/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.ChiSquare;
import org.apache.commons.math3.linear.*;

/** Lin–Sullivan GLS with an ordered correlation of sampling errors. */
final class Re2cCorrelation {
    private final double[][] correlation;
    // A missing-study pattern has the same factorization for every variant.
    private final Map<BitSet, DecompositionSolver> solvers = new LinkedHashMap<>(16, .75f, true) {
        @Override protected boolean removeEldestEntry(Map.Entry<BitSet, DecompositionSolver> eldest) {
            return size() > 32;
        }
    };

    Re2cCorrelation(double[][] matrix) {
        correlation = matrix;
        int n = matrix.length;
        if (n < 2) throw new IllegalArgumentException("At least two studies are required");
        for (double[] row : matrix)
            if (row.length != n) throw new IllegalArgumentException("Correlation matrix must be square");
        for (int i = 0; i < n; i++) {
            if (matrix[i][i] != 1) throw new IllegalArgumentException("Correlation diagonal must be one");
            for (int j = 0; j < i; j++) {
                double a = matrix[i][j], b = matrix[j][i];
                if (!Double.isFinite(a) || !Double.isFinite(b) || Math.abs(a) >= 1 || Math.abs(b) >= 1 || a != b)
                    throw new IllegalArgumentException("Expected a symmetric positive definite correlation matrix with |r| < 1");
            }
        }
        BitSet all = new BitSet(n);
        all.set(0, n);
        solvers.put(all, factor(matrix));
    }

    static double[][] read(Path path) throws IOException {
        List<double[]> matrix = new ArrayList<>();
        try (var in = FollowupSupport.textReader(path)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] cells = line.strip().split("\\s+");
                double[] row = new double[cells.length];
                for (int j = 0; j < row.length; j++) row[j] = Double.parseDouble(cells[j]);
                matrix.add(row);
            }
        }
        return matrix.toArray(double[][]::new);
    }

    private static DecompositionSolver factor(double[][] matrix) {
        try {
            return new CholeskyDecomposition(new Array2DRowRealMatrix(matrix, false), 1e-12, 0).getSolver();
        } catch (NonPositiveDefiniteMatrixException ex) {
            throw new IllegalArgumentException("Sampling correlation must be positive definite. Check study order and overlap counts", ex);
        }
    }

    record Result(double beta, double variance, double se, double z, double p, double q, double qP) {}

    Result fit(double[] effects, double[] errors, BitSet mask) {
        int[] idx = mask.stream().toArray();
        DecompositionSolver solver = solvers.get(mask);
        if (solver == null) {
            double[][] subset = new double[idx.length][idx.length];
            for (int i = 0; i < idx.length; i++)
                for (int j = 0; j < idx.length; j++) subset[i][j] = correlation[idx[i]][idx[j]];
            solver = factor(subset);
            solvers.put((BitSet) mask.clone(), solver);
        }
        double scale = Double.POSITIVE_INFINITY;
        for (int i : idx) scale = Math.min(scale, errors[i]);
        double[] x = new double[idx.length], y = new double[idx.length];
        for (int j = 0; j < idx.length; j++) {
            x[j] = scale / errors[idx[j]];
            y[j] = effects[idx[j]] * x[j];
        }
        var design = new ArrayRealVector(x, false);
        var solved = solver.solve(design);
        double info = design.dotProduct(solved);
        double beta = new ArrayRealVector(y, false).dotProduct(solved) / info;
        double se = scale / Math.sqrt(info), variance = se * se, z = beta / se;
        double[] residuals = new double[idx.length];
        for (int j = 0; j < idx.length; j++) residuals[j] = (effects[idx[j]] - beta) / errors[idx[j]];
        var residual = new ArrayRealVector(residuals, false);
        double q = residual.dotProduct(solver.solve(residual));
        if (!(variance > 0) || !Double.isFinite(variance) || !Double.isFinite(z) || !(q >= 0) || !Double.isFinite(q))
            throw new ArithmeticException("GLS result outside supported numerical range. Check effect and standard-error scales");
        return new Result(beta, variance, se, z, ChiSquare.cumulative(z*z, 1, false, false),
                q, ChiSquare.cumulative(q, idx.length - 1, false, false));
    }
}
