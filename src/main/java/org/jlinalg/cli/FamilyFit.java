/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.*;
import org.jlinalg.pedigree.Pedigree;
import org.jlinalg.cli.FamilyData.Selected;

/**
 * Gaussian mixed model with random intercepts correlated by the pedigree.
 * Diagonalize each observed submatrix once. Profile the scale of (1-h)I+hA,
 * with A the numerator relationship, for ML or REML.
 */
final class FamilyFit {
    record Result(String status, double logLik, double sigma2, double familyVariance,
                  double[] estimates, double[] se, double[] fixed, double[] random,
                  double[] residual, double[] z) {}

    static final class Unestimable extends Exception {
        private static final long serialVersionUID = 1L;
        Unestimable(String message) { super(message); }
    }

    private record Block(int[] rows, double[][] vectors) {}
    private record Point(double h, double logLik, double variance, double[] beta, RealMatrix inverse) {}
    private final List<Block> blocks = new ArrayList<>();
    private final int n, p;
    private final boolean reml;
    private final double[] eigenvalues, y, rotatedY;
    private final double[][] x, rotatedX;
    private final RealMatrix transform;
    private final double logVolume;

    FamilyFit(Map<String,Pedigree> families, List<Selected> data, boolean square, boolean reml)
            throws Unestimable {
        this.reml = reml;
        n = data.size();
        p = square ? 4 : 3;
        if (n <= p) throw new Unestimable("Insufficient complete observations");
        y = new double[n];
        x = new double[n][p];
        eigenvalues = new double[n];
        rotatedX = new double[n][p];
        rotatedY = new double[n];
        var groups = new LinkedHashMap<String,List<Integer>>();
        double center = data.stream().mapToDouble(r -> r.subject().age()).average().orElseThrow();
        double scale = 0;
        for (var r : data) scale = Math.max(scale, Math.abs(r.subject().age() - center));
        if (!(scale > 0 && Double.isFinite(scale))) throw new Unestimable("Age has no finite variation");

        // X_centered = X_original T. Transform coefficients and the REML determinant back.
        double a = -center / scale, b = 1 / scale;
        transform = MatrixUtils.createRealIdentityMatrix(p);
        transform.setEntry(0, 1, a);
        transform.setEntry(1, 1, b);
        if (square) {
            transform.setEntry(0, 2, a * a);
            transform.setEntry(1, 2, 2 * a * b);
            transform.setEntry(2, 2, b * b);
        }
        logVolume = (square ? 3 : 1) * Math.log(scale);
        for (int i = 0; i < n; i++) {
            var s = data.get(i).subject();
            groups.computeIfAbsent(s.id().family(), k -> new ArrayList<>()).add(i);
            y[i] = data.get(i).value();
            x[i][0] = 1;
            x[i][1] = (s.age() - center) / scale;
            if (square) x[i][2] = x[i][1] * x[i][1];
            x[i][p - 1] = s.sex() - 1;
        }
        for (var entry : groups.entrySet()) {
            var ped = families.get(entry.getKey());
            int[] rows = entry.getValue().stream().mapToInt(Integer::intValue).toArray();
            int m = rows.length;
            double[][] rel = new double[m][m];
            for (int i = 0; i < m; i++) {
                String id = data.get(rows[i]).subject().id().person();
                for (int j = 0; j <= i; j++)
                    rel[i][j] = rel[j][i] = ped.relationship(id, data.get(rows[j]).subject().id().person());
            }
            if (m == 1) rotate(rows, new double[][]{{1}}, rel[0]);
            else {
                var decomp = new EigenDecomposition(new Array2DRowRealMatrix(rel, false));
                rotate(rows, decomp.getV().getData(), decomp.getRealEigenvalues());
            }
        }
        var range = Arrays.stream(eigenvalues).summaryStatistics();
        if (!(range.getMin() > 0)) throw new Unestimable("Relationship matrix is not positive definite");
        if (range.getMax() - range.getMin() < 1e-12)
            throw new Unestimable("Relatedness has no variation among retained participants");
    }

    private void rotate(int[] rows, double[][] u, double[] values) {
        blocks.add(new Block(rows, u));
        for (int i = 0; i < rows.length; i++) {
            int r = rows[i];
            eigenvalues[r] = values[i];
            for (int j = 0; j < rows.length; j++) {
                rotatedY[r] += u[j][i] * y[rows[j]];
                for (int k = 0; k < p; k++) rotatedX[r][k] += u[j][i] * x[rows[j]][k];
            }
        }
    }

    private static double dot(double[] row, double[] beta) {
        double s = 0;
        for (int i = 0; i < beta.length; i++) s += row[i] * beta[i];
        return s;
    }

    private double diagonal(int i, double h) {
        return (1 - h) + h * eigenvalues[i];
    }

    private Point profile(double h) {
        double[][] gram = new double[p][p];
        double[] rhs = new double[p];
        double logDet = 0;
        for (int i = 0; i < n; i++) {
            double d = diagonal(i, h);
            logDet += Math.log(d);
            for (int j = 0; j < p; j++) {
                double weighted = rotatedX[i][j] / d;
                rhs[j] += weighted * rotatedY[i];
                for (int k = 0; k <= j; k++) gram[j][k] += weighted * rotatedX[i][k];
            }
        }
        for (int j = 0; j < p; j++)
            for (int k = 0; k < j; k++) gram[k][j] = gram[j][k];
        var chol = new CholeskyDecomposition(new Array2DRowRealMatrix(gram, false), 1e-12, 1e-13 * n);
        var solver = chol.getSolver();
        double[] beta = solver.solve(new ArrayRealVector(rhs, false)).toArray();
        double ss = 0;
        for (int i = 0; i < n; i++) {
            double e = rotatedY[i] - dot(rotatedX[i], beta);
            ss += e * e / diagonal(i, h);
        }
        int df = reml ? n - p : n;
        if (reml) logDet += Math.log(chol.getDeterminant()) + 2 * logVolume;
        double v = ss / df;
        double ll = -0.5 * (logDet + df * (Math.log(2 * Math.PI) + 1 + Math.log(v)));
        return new Point(h, ll, v, beta, solver.getInverse());
    }

    // Include both exact boundaries and refine local maxima, including the two edge intervals.
    private Point optimum() throws Unestimable {
        int steps = 32;
        Point[] grid = new Point[steps + 1];
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for (int i = 0; i <= steps; i++) {
            double ll = (grid[i] = profile((double)i / steps)).logLik;
            if (!Double.isFinite(ll)) throw new Unestimable("Nonfinite likelihood or no residual variation");
            min = Math.min(min, ll);
            max = Math.max(max, ll);
        }
        if (max - min < 1e-10) throw new Unestimable("Flat likelihood. Check pedigree and design");
        Point best = grid[0].logLik >= grid[steps].logLik ? grid[0] : grid[steps];
        for (int i = 0; i <= steps; i++) {
            if (i > 0 && grid[i - 1].logLik > grid[i].logLik ||
                    i < steps && grid[i + 1].logLik > grid[i].logLik) continue;
            double lo = grid[Math.max(i - 1, 0)].h, hi = grid[Math.min(i + 1, steps)].h;
            var maximum = new BrentOptimizer(1e-11, 1e-13).optimize(new MaxEval(128),
                    new UnivariateObjectiveFunction(h -> profile(h).logLik), GoalType.MAXIMIZE,
                    new SearchInterval(lo, hi, grid[i].h));
            if (maximum.getValue() > best.logLik + 1e-10) best = profile(maximum.getPoint());
        }
        return best;
    }

    Result fit(boolean kinship) throws Unestimable {
        Point fit;
        try {
            fit = optimum();
        } catch (NonPositiveDefiniteMatrixException e) {
            throw new Unestimable("Singular design. Check the age and sex terms");
        }
        double h = fit.h;
        if (h == 1) throw new Unestimable("BOUNDARY_HIGH. Zero residual variance prevents standardization");
        double[] beta = transform.operate(fit.beta), se = new double[p];
        var covariance = transform.multiply(fit.inverse).multiply(transform.transpose());
        for (int j = 0; j < p; j++) {
            se[j] = Math.sqrt(covariance.getEntry(j, j) * fit.variance);
            if (!Double.isFinite(beta[j]) || !Double.isFinite(se[j]))
                throw new Unestimable("Nonfinite fixed effects or standard errors");
        }
        double[] fixed = new double[n], random = new double[n], residual = new double[n], z = new double[n];
        // E[b | y] = h A ((1-h) I + h A)^-1 (y - X beta).
        for (var block : blocks) {
            for (int i = 0; i < block.rows.length; i++) {
                int r = block.rows[i];
                double projected = (rotatedY[r] - dot(rotatedX[r], fit.beta))
                        * h * eigenvalues[r] / diagonal(r, h);
                for (int j = 0; j < block.rows.length; j++)
                    random[block.rows[j]] += block.vectors[j][i] * projected;
            }
        }
        double mean = 0, ss = 0, amplitude = 0;
        for (int i = 0; i < n; i++) {
            fixed[i] = dot(x[i], fit.beta);
            residual[i] = y[i] - fixed[i] - random[i];
            double delta = residual[i] - mean;
            mean += delta / (i + 1);
            ss += delta * (residual[i] - mean);
            amplitude = Math.max(amplitude, Math.abs(y[i]));
        }
        double sd = Math.sqrt(ss / (n - 1));
        if (!Double.isFinite(sd) || sd <= Math.ulp(amplitude) * 128)
            throw new Unestimable("No numerically reliable residual variation");
        for (int i = 0; i < n; i++) z[i] = (residual[i] - mean) / sd;
        // The same covariance is obtained with twice the multiplier on K = A/2.
        return new Result(h == 0 ? "BOUNDARY_ZERO" : "OK", fit.logLik, (1 - h) * fit.variance,
                h * fit.variance * (kinship ? 2 : 1), beta, se, fixed, random, residual, z);
    }
}
