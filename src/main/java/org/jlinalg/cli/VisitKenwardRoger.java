/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import org.apache.commons.math3.linear.RealMatrix;

/**
 * Kenward and Roger (1997), Biometrics 53, 983-997. Linear covariance
 * adjustment and F moments as in Halekoh and Hojsgaard (2014), JSS 59(9),
 * doi:10.18637/jss.v059.i09, and pbkrtest vcovAdj and KRmodcomp.
 * Specialization to one random intercept and a full cell-means design.
 */
final class VisitKenwardRoger {
    record Test(double statistic, double df, double scale) {}

    private final RealMatrix phi, adjusted, gradient;
    private final double scaleWeight, shapeWeight;

    VisitKenwardRoger(double[][] x, int[] group, double residualVariance, double randomVariance) {
        if (!positive(residualVariance) || !positive(randomVariance))
            throw new IllegalArgumentException("Kenward-Roger requires positive finite REML variance components");
        if (x == null || group == null || x.length != group.length || x.length == 0 ||
                x[0] == null || x[0].length == 0 || x[0].length >= x.length)
            throw new IllegalArgumentException("Supply a cell-means design with residual degrees of freedom");
        int n = x.length, p = x[0].length;
        int[] head = new int[n], next = new int[n], cell = new int[n];
        Arrays.fill(head, -1);
        int groups = 0;
        for (int i = 0; i < n; i++) {
            int g = group[i];
            if (g < 0 || g >= n || x[i] == null || x[i].length != p)
                throw new IllegalArgumentException("Check grouping and design at observation " + (i + 1));
            cell[i] = -1;
            for (int j = 0; j < p; j++) {
                if (x[i][j] == 0) continue;
                if (x[i][j] != 1 || cell[i] >= 0)
                    throw new IllegalArgumentException("Use a single cell indicator per observation");
                cell[i] = j;
            }
            if (cell[i] < 0) throw new IllegalArgumentException("Observation has no cell indicator");
            next[i] = head[g];
            head[g] = i;
            groups = Math.max(groups, g + 1);
        }
        if (groups < 2 || groups == n)
            throw new IllegalArgumentException("Require at least two groups and some repeated observations");

        // Work in units of residual variance. At the fit, take two fixed
        // linear covariance directions V = I + lambda J and (1+lambda) J,
        // where each group contributes an all-ones block to J. Relative to
        // V the first direction is identity. The second has one nonzero
        // eigenvalue d per group, on its normalized mean direction.
        double lambda = randomVariance / residualVariance;
        if (!positive(lambda)) throw new IllegalArgumentException("Unrepresentable variance ratio");
        double[][] information = new double[p][p], first = new double[p][p], second = new double[p][p];
        int[] count = new int[p], occupied = new int[p];
        double sum = 0, sumSquares = 0;
        for (int g = 0; g < groups; g++) {
            int size = 0, used = 0;
            for (int i = head[g]; i >= 0; i = next[i]) {
                if (count[cell[i]]++ == 0) occupied[used++] = cell[i];
                size++;
            }
            if (size == 0) throw new IllegalArgumentException("Use consecutive group indices starting at zero");
            double v = 1 / (1 + lambda * size);
            double d = (1 + lambda) * v * size;
            sum += d;
            sumSquares += d * d;
            for (int j = 0; j < used; j++) {
                int a = occupied[j];
                for (int k = 0; k < used; k++) {
                    int b = occupied[k];
                    double mean = (double) count[a] * count[b] / size;
                    double within = a == b ? (double) count[a] * (size - count[a]) / size : -mean;
                    information[a][b] += within + v * mean;
                    first[a][b] += d * v * mean;
                    second[a][b] += d * d * v * mean;
                }
            }
            for (int j = 0; j < used; j++) count[occupied[j]] = 0;
        }

        phi = inverse(new Array2DRowRealMatrix(information, false));
        RealMatrix d = new Array2DRowRealMatrix(first, false);
        RealMatrix e = new Array2DRowRealMatrix(second, false);
        RealMatrix product = phi.multiply(d);

        // Twice the expected REML information. Orthogonalize the second
        // direction against V so the two variance weights become diagonal.
        double df = n - p;
        double cross = sum - product.getTrace();
        double shape = sumSquares - 2 * traceProduct(phi, e) + traceProduct(product, product);
        double residual = shape - cross * cross / df;
        if (!positive(residual) || residual <= 1e-12 * sumSquares)
            throw new IllegalArgumentException("Kenward-Roger variance components cannot be separated");
        scaleWeight = 2 / df;
        shapeWeight = 2 / residual;
        gradient = symmetric(product.multiply(phi).subtract(phi.scalarMultiply(cross / df)));

        // The scale direction contributes zero to Q_ij - P_i Phi P_j.
        // Consequently only the second direction contributes to the bias.
        RealMatrix bias = phi.multiply(e.subtract(d.multiply(product))).multiply(phi);
        adjusted = symmetric(phi.add(bias.scalarMultiply(2 * shapeWeight))).scalarMultiply(residualVariance);
        for (int j = 0; j < p; j++) {
            if (!positive(adjusted.getEntry(j, j)))
                throw new IllegalArgumentException("Invalid Kenward-Roger cell variance");
        }
    }

    RealMatrix covariance() { return adjusted.copy(); }

    /** Joint test of L beta = 0. The numerator df is the number of independent rows of L. */
    Test test(double[][] contrasts, double[] beta) {
        int p = phi.getRowDimension();
        if (contrasts == null || contrasts.length == 0 || contrasts.length > p || beta == null || beta.length != p)
            throw new IllegalArgumentException("Check Kenward-Roger contrast and cell dimensions");
        for (double value : beta)
            if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite fitted cell mean");
        for (double[] row : contrasts) {
            if (row == null || row.length != p) throw new IllegalArgumentException("Wrong contrast width");
            for (double value : row)
                if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite contrast coefficient");
        }
        RealMatrix l = new Array2DRowRealMatrix(contrasts, false), lt = l.transpose();
        double q = contrasts.length;
        // For the moments, use unadjusted covariance and take traces in
        // contrast space. The scale derivative reduces to the q by q identity.
        RealMatrix z = inverse(l.multiply(phi).multiply(lt)).multiply(l.multiply(gradient).multiply(lt));
        double trace = z.getTrace();
        double a1 = scaleWeight * q * q + shapeWeight * trace * trace;
        double a2 = scaleWeight * q + shapeWeight * traceProduct(z, z);
        if (!positive(a1) || !positive(a2))
            throw new IllegalArgumentException("Invalid Kenward-Roger moments");

        double df = 2 / a2, scale = 1;
        if (q > 1) {
            double b = (a1 + 6 * a2) / (2 * q);
            double g = ((q + 1) * a1 - (q + 4) * a2) / ((q + 2) * a2);
            double multiplier = b / (3 * q + 2 * (1 - g));
            double v0 = 1 + g * multiplier;
            double v1 = 1 - (q - g) * multiplier;
            double v2 = 1 - (q + 2 - g) * multiplier;
            if (Math.abs(v0) < 1e-10) v0 = 0;
            double u = 1 - a2 / q;
            double ratio = Math.abs(u) < 1e-14 && Math.abs(v1) < 1e-14 ? 1 : u / v1;
            // Multiply through by v2 to allow the limiting case df=4.
            df = 4 + (q + 2) * v2 / (ratio * ratio * v0 - v2);
            if (Math.abs(df - 2) >= 0.01) scale = df * u / (df - 2);
        }
        double[] effect = l.operate(beta);
        double[] solved = inverse(l.multiply(adjusted).multiply(lt)).operate(effect);
        double wald = 0;
        for (int i = 0; i < effect.length; i++) wald += effect[i] * solved[i];
        double statistic = scale * wald / q;
        if (!positive(df) || !positive(scale) || !(statistic >= 0 && Double.isFinite(statistic)))
            throw new IllegalArgumentException("Kenward-Roger moments do not define a finite F test");
        return new Test(statistic, df, scale);
    }

    private static boolean positive(double v) { return Double.isFinite(v) && v > 0; }

    private static double traceProduct(RealMatrix a, RealMatrix b) {
        double sum = 0;
        for (int i = 0; i < a.getRowDimension(); i++)
            for (int j = 0; j < a.getColumnDimension(); j++)
                sum += a.getEntry(i, j) * b.getEntry(j, i);
        return sum;
    }

    private static RealMatrix symmetric(RealMatrix a) {
        return a.add(a.transpose()).scalarMultiply(0.5);
    }

    // Normalize the diagonal so the Cholesky rank check is independent
    // of the units of the outcome and of each contrast.
    private static RealMatrix inverse(RealMatrix a) {
        RealMatrix matrix = symmetric(a);
        int p = matrix.getRowDimension();
        double[] sd = new double[p];
        for (int i = 0; i < p; i++) {
            sd[i] = Math.sqrt(matrix.getEntry(i, i));
            if (!positive(sd[i])) throw new IllegalArgumentException("Check empty cells and contrast rank");
        }
        for (int i = 0; i < p; i++)
            for (int j = 0; j < p; j++)
                matrix.setEntry(i, j, matrix.getEntry(i, j) / (sd[i] * sd[j]));
        RealMatrix inverse = new CholeskyDecomposition(matrix, 1e-11, 1e-13).getSolver().getInverse();
        for (int i = 0; i < p; i++)
            for (int j = 0; j < p; j++)
                inverse.setEntry(i, j, inverse.getEntry(i, j) / (sd[i] * sd[j]));
        return symmetric(inverse);
    }
}
