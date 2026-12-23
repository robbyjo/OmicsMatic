/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.*;
import org.apache.commons.math3.linear.*;

/** Parallel analysis with uncertainty in the column-major lower triangle of an LDSC estimate. */
public final class GeneticParallel {
    private final int n;
    private final double[][] root;
    private final double[] sd;
    private final double minimum;
    private final int clipped;

    public GeneticParallel(int traits, double[][] covariance) {
        if (traits < 3 || traits > 24) throw new IllegalArgumentException("Supply 3 to 24 traits");
        n = traits;
        int m = n * (n + 1) / 2;
        if (covariance.length != m) throw new IllegalArgumentException("Include the diagonal in V_Stand");
        double[][] v = symmetric(covariance);
        sd = new double[m];
        for (int i = 0; i < m; i++) {
            if (v[i][i] < 0) throw new IllegalArgumentException("Negative sampling variance at position " + (i + 1));
            sd[i] = Math.sqrt(v[i][i]);
        }
        // MASS::mvrnorm permits tiny negative eigenvalues relative to the leading one.
        // The symmetric square root avoids dependence on eigenvector signs and basis order.
        var eigen = new EigenDecomposition(MatrixUtils.createRealMatrix(v));
        double[] values = eigen.getRealEigenvalues();
        minimum = values[m - 1];
        if (!Double.isFinite(minimum) || !Double.isFinite(values[0]) || minimum < -1e-6 * Math.abs(values[0]))
            throw new IllegalArgumentException("V_Stand must be positive semidefinite. Check scaling and trait order");
        int count = 0;
        for (int i = 0; i < m; i++) {
            if (values[i] < 0) count++;
            values[i] = Math.sqrt(Math.max(0, values[i]));
        }
        clipped = count;
        RealMatrix q = eigen.getV();
        root = q.multiply(new DiagonalMatrix(values)).multiply(q.transpose()).getData();
    }

    public double minimumEigenvalue() { return minimum; }
    public int clippedEigenvalues() { return clipped; }

    /** Transform independent standard normals to the packed lower triangle of I + error. */
    public double[] sample(double[] z, boolean diagonal) {
        if (z.length != sd.length) throw new IllegalArgumentException("Wrong number of independent normals");
        double[] x = new double[z.length];
        int i = 0;
        for (int col = 0; col < n; col++) for (int row = col; row < n; row++, i++) {
            if (diagonal) x[i] = sd[i] * z[i];
            else for (int j = 0; j < z.length; j++) x[i] += root[i][j] * z[j];
            if (row == col) x[i] += 1;
            if (!Double.isFinite(x[i])) throw new IllegalArgumentException("Nonfinite null draw");
        }
        return x;
    }

    public double[] principalValues(double[] packed) {
        if (packed.length != sd.length) throw new IllegalArgumentException("Wrong triangle length");
        double[][] a = new double[n][n];
        int i = 0;
        for (int col = 0; col < n; col++) for (int row = col; row < n; row++)
            a[row][col] = a[col][row] = packed[i++];
        return new EigenDecomposition(MatrixUtils.createRealMatrix(a)).getRealEigenvalues();
    }

    /** Use the lower triangle, as for R's symmetric eigensolver. Do not smooth observed PCA inputs. */
    public static double[][] symmetric(double[][] a) {
        int n = a.length;
        double[][] b = new double[n][n];
        for (double[] row : a) if (row.length != n) throw new IllegalArgumentException("Expected a square matrix");
        for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
            double x = a[i][j], y = a[j][i];
            if (!Double.isFinite(x) || !Double.isFinite(y) ||
                    Math.abs(x - y) > 1e-12 * Math.max(Math.abs(x), Math.abs(y)))
                throw new IllegalArgumentException("Check matrix symmetry at " + (i + 1) + ", " + (j + 1));
            b[i][j] = b[j][i] = x;
        }
        return b;
    }

    /** The deposited script counts components before the first negative difference.
     *  The paper also describes the last strictly positive difference. Null means no crossing. */
    public record Comparison(List<Double> thresholds, Integer beforeFirstBelow, int lastAbove,
                             int ties, boolean recrossed) {}

    public static Comparison compare(double[] observed, double[][] nullValues, double probability) {
        if (nullValues.length < 2 || observed.length == 0 || !(probability > 0 && probability < 1))
            throw new IllegalArgumentException("Need at least two draws and a probability strictly between 0 and 1");
        double[] sample = new double[nullValues.length];
        List<Double> thresholds = new ArrayList<>();
        double pos = probability * (sample.length - 1);
        int low = (int) pos, high = (int) Math.ceil(pos);
        Integer first = null;
        int last = 0, ties = 0;
        for (int rank = 0; rank < observed.length; rank++) {
            if (!Double.isFinite(observed[rank])) throw new IllegalArgumentException("Nonfinite observed eigenvalue");
            for (int j = 0; j < sample.length; j++) {
                if (nullValues[j].length != observed.length || !Double.isFinite(nullValues[j][rank]))
                    throw new IllegalArgumentException("Invalid simulated spectrum at draw " + (j + 1));
                sample[j] = nullValues[j][rank];
            }
            Arrays.sort(sample);
            double h = pos - low;
            double q = sample[low] == sample[high] ? sample[low] : (1 - h) * sample[low] + h * sample[high];
            thresholds.add(q);
            if (first == null && observed[rank] < q) first = rank;
            if (observed[rank] > q) last = rank + 1;
            if (observed[rank] == q) ties++;
        }
        return new Comparison(List.copyOf(thresholds), first, last, ties, first != null && last > first);
    }
}
