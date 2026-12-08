/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.math3.linear.*;

/** The auto-solver policy and randomized range finder used by scikit-learn 0.24 and 1.2 PCA. */
final class SpageRandomizedPca {
    private SpageRandomizedPca() {}

    static boolean selected(int rows, int cols, int k) {
        return Math.max(rows, cols) > 500 && k < 0.8 * Math.min(rows, cols);
    }

    record Result(RealMatrix loadings, double[] singularValues) {}

    private record Factors(RealMatrix q, SingularValueDecomposition svd, boolean transposed) {}

    static Result fit(RealMatrix centered, int k, SpageRandomState random) {
        Factors f = decompose(centered, k, random);
        RealMatrix basis = f.transposed ? f.q.multiply(f.svd.getU()) : f.svd.getV();
        return new Result(basis.getSubMatrix(0, basis.getRowDimension()-1, 0, k-1), f.svd.getSingularValues());
    }

    /** sklearn PCA.fit_transform returns U times S, including for approximate SVDs. */
    static double[][] scores(RealMatrix centered, int k, SpageRandomState random) {
        Factors f = decompose(centered, k, random);
        RealMatrix u = f.transposed ? f.svd.getV() : f.q.multiply(f.svd.getU());
        return scaledScores(u, f.svd.getSingularValues(), k);
    }

    static double[][] scaledScores(RealMatrix u, double[] singular, int k) {
        double[][] result = u.getSubMatrix(0, u.getRowDimension()-1, 0, k-1).getData();
        for (double[] row : result) for (int j=0; j<k; j++) row[j] *= singular[j];
        return result;
    }

    private static Factors decompose(RealMatrix centered, int k, SpageRandomState random) {
        boolean transpose = centered.getRowDimension() < centered.getColumnDimension();
        RealMatrix a = transpose ? centered.transpose() : centered;
        RealMatrix at = a.transpose();
        int width = k + 10;
        double[][] draws = new double[a.getColumnDimension()][width];
        for (double[] row : draws) for (int j = 0; j < width; j++) row[j] = random.normal();
        RealMatrix q = new Array2DRowRealMatrix(draws, false);
        int iterations = k < 0.1 * a.getColumnDimension() ? 7 : 4;
        for (int i = 0; i < iterations; i++) {
            q = permutedLower(a.multiply(q));
            q = permutedLower(at.multiply(q));
        }
        q = thinQ(a.multiply(q));
        var svd = new SingularValueDecomposition(q.transpose().multiply(a));
        return new Factors(q, svd, transpose);
    }

    /** P L from partial-pivot LU, including scipy's rectangular shapes. */
    private static RealMatrix permutedLower(RealMatrix input) {
        double[][] data = input.getData();
        int n = data.length, p = data[0].length, width = Math.min(n, p);
        int[] order = new int[n];
        for (int i = 0; i < n; i++) order[i] = i;
        for (int k = 0; k < width; k++) {
            int pivot = k;
            for (int i = k+1; i < n; i++) if (Math.abs(data[i][k]) > Math.abs(data[pivot][k])) pivot = i;
            double[] tmp = data[pivot]; data[pivot] = data[k]; data[k] = tmp;
            int index = order[pivot]; order[pivot] = order[k]; order[k] = index;
            if (data[k][k] == 0) continue;
            for (int i = k+1; i < n; i++) {
                double scale = data[i][k] / data[k][k];
                data[i][k] = scale;
                for (int j = k+1; j < p; j++) data[i][j] -= scale*data[k][j];
            }
        }
        double[][] lower = new double[n][width];
        for (int i = 0; i < n; i++) {
            System.arraycopy(data[i], 0, lower[order[i]], 0, Math.min(i,width));
            if (i < width) lower[order[i]][i] = 1;
        }
        return new Array2DRowRealMatrix(lower, false);
    }

    /** Economy Householder Q. Allocating a cells-by-cells Q is prohibitive on real atlases. */
    private static RealMatrix thinQ(RealMatrix input) {
        double[][] a = input.getData();
        int n = a.length, width = Math.min(n, a[0].length);
        for (int k = 0; k < width; k++) {
            double norm = 0;
            for (int i = k; i < n; i++) norm = Math.hypot(norm, a[i][k]);
            if (norm == 0) continue;
            if (a[k][k] < 0) norm = -norm;
            for (int i = k; i < n; i++) a[i][k] /= norm;
            a[k][k] += 1;
            for (int j = k+1; j < width; j++) reflect(a, a, k, j);
        }
        double[][] q = new double[n][width];
        for (int k = width-1; k >= 0; k--) {
            q[k][k] = 1;
            if (a[k][k] != 0) for (int j = k; j < width; j++) reflect(a, q, k, j);
        }
        return new Array2DRowRealMatrix(q, false);
    }

    private static void reflect(double[][] a, double[][] target, int k, int col) {
        double dot = 0;
        for (int i = k; i < a.length; i++) dot += a[i][k]*target[i][col];
        double scale = -dot / a[k][k];
        for (int i = k; i < a.length; i++) target[i][col] += scale*a[i][k];
    }
}
