/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** Univariate Gaussian twin model with a common fixed-effect design and observed-data ML. */
final class TwinAceModel {
    record Fit(double a, double c, double e, double[] beta, double minus2LogLikelihood) {}

    private static final int MZ_SUM = 0, MZ_DIFF = 1, DZ_SUM = 2, DZ_DIFF = 3, SINGLE = 4;
    private static final double ROOT_TWO = Math.sqrt(2);
    private static final double MAX_LOG_RATIO = 32;
    private final int p, intercept, observations;
    private final int[] count = new int[5];
    private final double[] origin, scale;
    private final double[][][] strata;

    /** y and x are indexed by pair, then twin. One NaN outcome denotes a singleton. */
    static Fit fit(double[][] y, double[][][] x, boolean[] mz, String components) throws IOException {
        if (!("ACE".equals(components) || "AE".equals(components)
                || "CE".equals(components) || "E".equals(components)))
            throw new IOException("Choose ACE, AE, CE or E");
        return new TwinAceModel(y, x, mz).estimate(components);
    }

    private TwinAceModel(double[][] y, double[][][] x, boolean[] mz) throws IOException {
        if (y == null || x == null || mz == null || y.length == 0 || x.length != y.length || mz.length != y.length)
            throw new IOException("Supply matching outcomes, covariates and zygosity for each twin pair");
        int n = 0;
        double[] first = null;
        double firstY = 0;
        for (int i = 0; i < y.length; i++) {
            if (y[i] == null || y[i].length != 2 || x[i] == null || x[i].length != 2)
                throw new IOException("Expected two twin slots for pair " + (i + 1));
            int observed = 0;
            for (int t = 0; t < 2; t++) {
                if (Double.isNaN(y[i][t])) continue;
                double[] row = x[i][t];
                if (!Double.isFinite(y[i][t]) || row == null || row.length == 0
                        || (first != null && row.length != first.length))
                    throw new IOException("Invalid observed outcome or design in pair " + (i + 1));
                for (double v : row)
                    if (!Double.isFinite(v)) throw new IOException("Nonfinite covariate in pair " + (i + 1));
                if (first == null) {
                    first = row;
                    firstY = y[i][t];
                }
                observed++;
            }
            if (observed == 0) throw new IOException("Both outcomes missing for pair " + (i + 1));
            if (observed == 1) count[SINGLE]++;
            else {
                count[mz[i] ? MZ_SUM : DZ_SUM]++;
                count[mz[i] ? MZ_DIFF : DZ_DIFF]++;
            }
            n += observed;
        }
        if (count[MZ_SUM] == 0 || count[DZ_SUM] == 0)
            throw new IOException("Require at least one complete MZ and one complete DZ pair");
        p = first.length;
        observations = n;
        if (p >= n) throw new IOException("Too few observed outcomes for the covariate design");
        // Center on an observed row and equilibrate columns before QR. Keep the intercept intact.
        origin = Arrays.copyOf(first, p + 1);
        origin[p] = firstY;
        scale = new double[p + 1];
        for (int i = 0; i < y.length; i++) {
            for (int t = 0; t < 2; t++) {
                if (Double.isNaN(y[i][t])) continue;
                for (int j = 0; j <= p; j++) {
                    double value = j == p ? y[i][t] : x[i][t][j];
                    scale[j] = Math.max(scale[j], Math.abs(value - origin[j]));
                }
            }
        }
        int constant = -1;
        for (int j = 0; j < p; j++) {
            if (scale[j] == 0 && origin[j] == 1 && constant < 0) {
                constant = j;
                scale[j] = 1;
                origin[j] = 0;
            }
            if (!(scale[j] > 0 && Double.isFinite(scale[j])))
                throw new IOException("Rank deficient or unscalable covariate design");
        }
        if (constant < 0) throw new IOException("Supply an intercept column of ones");
        intercept = constant;
        if (!(scale[p] > 0 && Double.isFinite(scale[p]))) throw new IOException("No usable outcome variation");

        // Each stratum has a common variance. Its triangular factor preserves every residual norm.
        strata = new double[5][p + 1][p + 1];
        for (int i = 0; i < y.length; i++) {
            double[] a = normalize(x[i][0], y[i][0]), b = normalize(x[i][1], y[i][1]);
            if (a == null || b == null) {
                append(strata[SINGLE], a == null ? b : a);
            } else {
                for (int j = 0; j <= p; j++) {
                    double left = a[j];
                    a[j] = (left + b[j]) / ROOT_TWO;
                    b[j] = (left - b[j]) / ROOT_TWO;
                }
                append(strata[mz[i] ? MZ_SUM : DZ_SUM], a);
                append(strata[mz[i] ? MZ_DIFF : DZ_DIFF], b);
            }
        }
    }

    private double[] normalize(double[] x, double y) {
        if (Double.isNaN(y)) return null;
        double[] row = new double[p + 1];
        for (int j = 0; j < p; j++) row[j] = (x[j] - origin[j]) / scale[j];
        row[p] = (y - origin[p]) / scale[p];
        return row;
    }

    /** Append a row to a triangular QR factor using Givens rotations. Consumes the row. */
    private static void append(double[][] r, double[] row) {
        for (int j = 0; j < row.length; j++) {
            if (row[j] == 0) continue;
            double norm = Math.hypot(r[j][j], row[j]);
            double cos = r[j][j] / norm, sin = row[j] / norm;
            r[j][j] = norm;
            for (int k = j + 1; k < row.length; k++) {
                double v = r[j][k];
                r[j][k] = cos * v + sin * row[k];
                row[k] = cos * row[k] - sin * v;
            }
        }
    }

    private int rank(boolean withOutcome, int... groups) {
        int columns = withOutcome ? p + 1 : p;
        double[][] rows = new double[groups.length * (p + 1)][columns];
        int index = 0;
        for (int g : groups)
            for (double[] row : strata[g]) System.arraycopy(row, 0, rows[index++], 0, columns);
        return new SingularValueDecomposition(new Array2DRowRealMatrix(rows, false)).getRank();
    }

    // u=-log(1-r_MZ), v=-log(1-r_DZ). Feasible v ranges from ae(u) to u.
    private record Point(double u, double v, double loss, double du, double dv, double variance, double[] beta) {}

    private Point profile(double u, double v) throws IOException {
        double em = Math.exp(-u), ed = Math.exp(-v);
        double[] lambda = {2 - em, em, 2 - ed, ed, 1};
        double[][] r = new double[p + 1][p + 1];
        double[] work = new double[p + 1];
        double logDet = 0;
        for (int g = 0; g < strata.length; g++) {
            if (count[g] == 0) continue;
            double w = 1 / Math.sqrt(lambda[g]);
            logDet += count[g] * Math.log(lambda[g]);
            for (double[] row : strata[g]) {
                for (int j = 0; j <= p; j++) work[j] = row[j] * w;
                append(r, work);
            }
        }
        double[] beta = new double[p];
        for (int i = p - 1; i >= 0; i--) {
            double b = r[i][p];
            for (int j = i + 1; j < p; j++) b -= r[i][j] * beta[j];
            beta[i] = b / r[i][i];
            if (!Double.isFinite(beta[i])) throw new IOException("Unresolved weighted twin design");
        }
        double[] ss = new double[5];
        double rss = 0;
        for (int g = 0; g < strata.length; g++) {
            for (double[] row : strata[g]) {
                double residual = row[p];
                for (int j = 0; j < p; j++) residual -= row[j] * beta[j];
                ss[g] += residual * residual;
            }
            ss[g] /= lambda[g];
            rss += ss[g];
        }
        double variance = rss / observations;
        if (!(variance > 0 && Double.isFinite(variance))) throw new IOException("Undefined residual variance");
        // The GLS normal equations cancel the derivative of beta in the likelihood score.
        for (int g = 0; g < 4; g++) ss[g] = count[g] - ss[g] / variance;
        double du = ss[MZ_SUM] * em / lambda[MZ_SUM] - ss[MZ_DIFF];
        double dv = ss[DZ_SUM] * ed / lambda[DZ_SUM] - ss[DZ_DIFF];
        return new Point(u, v, Math.log(variance) + logDet / observations, du, dv, variance, beta);
    }

    private static double ae(double u) { return -Math.log1p(.5 * Math.expm1(-u)); }

    private enum Path { AE, CE, JOINT, DZ }

    /** Profile slope along the selected boundary, or the partial slope for an interior optimum. */
    private static double slope(Point p, Path path) {
        if (path == Path.DZ) return p.dv;
        // At E both edges meet. The lower envelope takes the smaller one-sided derivative.
        if (path == Path.JOINT && p.u == 0) return p.du + Math.min(.5 * p.dv, p.dv);
        if (path == Path.CE || (path == Path.JOINT && p.v == p.u)) return p.du + p.dv;
        if (path == Path.AE || p.v == ae(p.u)) return p.du + p.dv / (1 + Math.exp(p.u));
        return p.du;
    }

    @FunctionalInterface
    private interface Curve { Point at(double t) throws IOException; }

    // Include both endpoints and bracket local minima in log variance-ratio coordinates.
    private static Point minimize(Curve curve, double lo, double hi, Path path) throws IOException {
        Point previous = curve.at(lo), best = previous;
        if (lo == hi) return best;
        double start = lo;
        while (start < hi) {
            double end = Math.min(hi, start + (start < 2 ? .125 : .5));
            Point next = curve.at(end);
            if (slope(previous, path) < 0 && slope(next, path) >= 0) {
                double left = start, right = end;
                Point candidate = next;
                for (int j = 0; j < 43; j++) {
                    double mid = (left + right) / 2;
                    candidate = curve.at(mid);
                    if (slope(candidate, path) < 0) left = mid;
                    else right = mid;
                }
                if (candidate.loss < best.loss) best = candidate;
            }
            if (end == hi && next.loss < best.loss) best = next;
            previous = next;
            start = end;
        }
        return best;
    }

    private Fit estimate(String components) throws IOException {
        int[] all = {MZ_SUM, MZ_DIFF, DZ_SUM, DZ_DIFF, SINGLE};
        if (rank(false, all) != p) throw new IOException("Rank deficient fixed-effect design");
        if (rank(true, all) != p + 1) throw new IOException("Exact fit leaves no residual variance");
        boolean hasA = components.contains("A"), hasC = components.contains("C");
        if (hasA || hasC) {
            int[] contrasts = hasA ? new int[] {MZ_DIFF} : new int[] {MZ_DIFF, DZ_DIFF};
            if (rank(true, contrasts) == rank(false, contrasts))
                throw new IOException("Singular likelihood at E=0. Check perfectly predicted twin contrasts");
        }
        Point best = profile(0, 0);
        if (hasA) {
            Point edge = minimize(u -> profile(u, ae(u)), 0, MAX_LOG_RATIO, Path.AE);
            if (edge.loss < best.loss - 1e-14) best = edge;
        }
        if (hasC) {
            Point edge = minimize(u -> profile(u, u), 0, MAX_LOG_RATIO, Path.CE);
            if (edge.loss < best.loss - 1e-14) best = edge;
        }
        if (hasA && hasC) {
            Point joint = minimize(u -> minimize(v -> profile(u, v), ae(u), u, Path.DZ),
                    0, MAX_LOG_RATIO, Path.JOINT);
            if (joint.loss < best.loss - 1e-14) best = joint;
        }
        if (best.u >= MAX_LOG_RATIO - 1e-8)
            throw new IOException("Unresolved near-singular twin covariance at E=0");
        double tol = 1e-7 * observations;
        if (hasA || hasC) {
            Path path = hasA && hasC ? Path.JOINT : hasA ? Path.AE : Path.CE;
            double derivative = slope(best, path);
            boolean unresolved = best.u == 0 ? derivative < -tol : Math.abs(derivative) > tol;
            if (hasA && hasC && best.u > 0) {
                if (best.v > ae(best.u) && best.dv > tol) unresolved = true;
                if (best.v < best.u && best.dv < -tol) unresolved = true;
            }
            if (unresolved) throw new IOException("Unresolved likelihood gradient in " + components + " model");
        }
        double variance = best.variance * scale[p] * scale[p];
        double e = variance * Math.exp(-best.u);
        double a = 2 * variance * (Math.exp(-best.v) - Math.exp(-best.u));
        double c = best.v == ae(best.u) ? 0 : variance - e - a;
        if (best.v == ae(best.u)) a = variance - e;
        double[] beta = best.beta.clone();
        double offset = origin[p];
        for (int j = 0; j < p; j++) {
            beta[j] *= scale[p] / scale[j];
            offset -= origin[j] * beta[j];
        }
        beta[intercept] += offset;
        double likelihood = observations * (Math.log(2 * Math.PI) + 1 + 2 * Math.log(scale[p]) + best.loss);
        if (!(a >= 0 && c >= 0 && e > 0 && Double.isFinite(variance) && Double.isFinite(likelihood))
                || !Arrays.stream(beta).allMatch(Double::isFinite))
            throw new IOException("Nonfinite or unresolved twin model estimates");
        return new Fit(a, c, e, beta, likelihood);
    }
}
