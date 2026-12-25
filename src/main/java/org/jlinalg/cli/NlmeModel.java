/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.optim.*;
import org.apache.commons.math3.optim.nonlinear.scalar.*;
import org.apache.commons.math3.optim.nonlinear.scalar.noderiv.*;
import org.apache.commons.math3.optim.univariate.*;

/** Gaussian one-level lme, profiled over the fixed effects and residual variance. */
final class NlmeModel {
    enum RandomEffect { INTERCEPT, SLOPE, BOTH }
    record Row(String subject, double time, double response, double[] x) {}
    record Fit(double logLik, int parameters, double sigma, double[] beta, double[][] covariance,
               double[][] random, Map<String,double[]> effects, int[] degrees, boolean boundary) {}
    private record Profile(double deviance, double rss, double[] beta, double[][] inverse) {}
    private record Whitening(double l00, double l10, double l11, double logDet) {}

    // Relative covariance factor in scaled time coordinates, including singular cases.
    private record Factor(double a, double b, double c) {
        double[][] covariance(double variance, double scale) {
            double cross = a * b * variance / scale;
            return new double[][] {{a * a * variance, cross},
                    {cross, (b * b + c * c) * variance / (scale * scale)}};
        }
    }

    private final List<Row> rows;
    private final RandomEffect structure;
    private final int p, residualDf;
    private final boolean reml;
    private final double timeScale;
    private final double[] scale;
    private final double[][] within;
    private final List<Block> blocks = new ArrayList<>();

    // A block needs at most two directions: a constant and centered time.
    // Other directions have identity covariance and are accumulated only once.
    private final class Block {
        final String id;
        final double rootN, mean, spread;
        final double[] first = new double[p + 1], second = new double[p + 1];

        Block(String id, List<Row> data) {
            this.id = id;
            rootN = Math.sqrt(data.size());
            mean = data.stream().mapToDouble(r -> r.time / timeScale).average().orElseThrow();
            double norm = 0;
            for (Row r : data) norm = Math.hypot(norm, r.time / timeScale - mean);
            spread = data.size() == 1 || norm < 1e-14 * rootN ? 0 : norm;
            for (Row r : data) {
                double u = centered(r);
                for (int j = 0; j <= p; j++) {
                    double value = entry(r, j);
                    first[j] += value / rootN;
                    second[j] += value * u;
                }
            }
            double[] remainder = new double[p + 1];
            for (Row r : data) {
                double u = centered(r);
                for (int j = 0; j <= p; j++)
                    remainder[j] = entry(r, j) - first[j] / rootN - second[j] * u;
                accumulate(within, remainder);
            }
        }

        double centered(Row row) {
            return spread == 0 ? 0 : (row.time / timeScale - mean) / spread;
        }

        double entry(Row r, int j) {
            return (j == p ? r.response : r.x[j]) / scale[j];
        }

        // Cholesky of I + R L L' R' on these directions. Its determinant
        // as a sum of squares avoids cancellation near perfect correlation.
        Whitening whiten(Factor f) {
            double a = rootN * (f.a + mean * f.b), b = rootN * mean * f.c;
            double c = spread * f.b, d = spread * f.c;
            double product = rootN * spread * f.a * f.c;
            double det = 1 + a*a + b*b + c*c + d*d + product*product;
            double l = Math.sqrt(1 + a*a + b*b);
            return new Whitening(l, (a*c + b*d) / l, Math.sqrt(det) / l, Math.log(det));
        }

        double[] predict(Factor f, double[] beta) {
            Whitening w = whiten(f);
            double v = first[p], u = second[p];
            for (int j = 0; j < p; j++) {
                v -= first[j] * beta[j];
                u -= second[j] * beta[j];
            }
            double z0 = v / w.l00;
            double z1 = (u - w.l10 * z0) / w.l11;
            double right = z1 / w.l11;
            double left = (z0 - w.l10 * right) / w.l00;
            double intercept = rootN * left;
            double slope = mean * intercept + spread * right;
            double common = f.a * intercept + f.b * slope;
            return new double[] {scale[p] * f.a * common,
                    scale[p] * (f.b * common + f.c * f.c * slope) / timeScale};
        }
    }

    private static void accumulate(double[][] dest, double[] v) {
        for (int i = 0; i < v.length; i++)
            for (int j = 0; j <= i; j++) dest[i][j] += v[i] * v[j];
    }

    NlmeModel(List<Row> rows, RandomEffect structure, boolean reml) throws IOException {
        this.rows = rows;
        this.structure = structure;
        this.reml = reml;
        p = rows.get(0).x.length;
        residualDf = rows.size() - (reml ? p : 0);
        if (rows.size() <= p) throw new IOException("Supply more measurements than fixed terms");
        var groups = new LinkedHashMap<String,List<Row>>();
        double maxTime = 0;
        scale = new double[p + 1];
        for (Row r : rows) {
            groups.computeIfAbsent(r.subject, k -> new ArrayList<>()).add(r);
            maxTime = Math.max(maxTime, Math.abs(r.time));
            for (int i = 0; i < p; i++) scale[i] = Math.max(scale[i], Math.abs(r.x[i]));
            scale[p] = Math.max(scale[p], Math.abs(r.response));
        }
        for (int j = 0; j < p; j++)
            if (scale[j] == 0) throw new IOException("Remove zero or linearly dependent fixed terms");
        if (scale[p] == 0 || groups.size() < 2 || groups.size() == rows.size())
            throw unavailable("Supply a varying response and multiple subjects with repeated measurements");
        if (maxTime == 0 && structure != RandomEffect.INTERCEPT)
            throw unavailable("Supply nonzero time values to estimate a random slope");
        timeScale = maxTime == 0 ? 1 : maxTime;
        within = new double[p + 1][p + 1];
        groups.forEach((id, data) -> blocks.add(new Block(id, data)));
        if (!identifiable()) throw unavailable("Random covariance and residual variance are not identifiable. "
                + "Supply additional time points or choose a simpler random structure");
        if (profile(new Factor(0, 0, 0)) == null)
            throw new IOException("Check the fixed design rank and residual variation");
    }

    private static VariantScoreAnalysis.Unavailable unavailable(String reason) {
        return new VariantScoreAnalysis.Unavailable(reason + ". See nlme --help");
    }

    // Check linear independence of covariance components with their Frobenius
    // Gram matrix. Singleton subjects still contribute to the likelihood.
    private boolean identifiable() {
        double[][] gram = new double[4][4];
        for (Block g : blocks) {
            double n = g.rootN * g.rootN, s = n * g.mean, ss = s * g.mean + g.spread * g.spread;
            gram[0][0] += n;
            gram[1][0] += n;
            gram[1][1] += n*n;
            gram[2][0] += 2*s;
            gram[2][1] += 2*n*s;
            gram[2][2] += 2*(n*ss + s*s);
            gram[3][0] += ss;
            gram[3][1] += s*s;
            gram[3][2] += 2*ss*s;
            gram[3][3] += ss*ss;
        }
        int[] keep = switch (structure) {
            case INTERCEPT -> new int[]{0, 1};
            case SLOPE -> new int[]{0, 3};
            case BOTH -> new int[]{0, 1, 2, 3};
        };
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < i; j++) gram[j][i] = gram[i][j];
        var info = new Array2DRowRealMatrix(gram, false).getSubMatrix(keep, keep);
        return new SingularValueDecomposition(info).getRank() == keep.length;
    }

    private Profile profile(Factor f) {
        double[][] gram = new double[p + 1][];
        for (int j = 0; j <= p; j++) gram[j] = within[j].clone();
        double logDet = 0;
        double[] first = new double[p + 1], second = new double[p + 1];
        for (Block g : blocks) {
            Whitening w = g.whiten(f);
            logDet += w.logDet;
            for (int j = 0; j <= p; j++) {
                first[j] = g.first[j] / w.l00;
                second[j] = (g.second[j] - w.l10 * first[j]) / w.l11;
            }
            accumulate(gram, first);
            accumulate(gram, second);
        }
        double[][] normal = new double[p][p];
        for (int j = 0; j < p; j++)
            for (int k = 0; k <= j; k++) normal[k][j] = normal[j][k] = gram[j][k];
        CholeskyDecomposition cholesky;
        try {
            cholesky = new CholeskyDecomposition(new Array2DRowRealMatrix(normal, false), 1e-12, 1e-13);
        } catch (NonPositiveDefiniteMatrixException ex) {
            return null;
        }
        var solve = cholesky.getSolver();
        double[] beta = solve.solve(new ArrayRealVector(gram[p], 0, p)).toArray();
        double rss = gram[p][p];
        for (int j = 0; j < p; j++) rss = Math.fma(-gram[p][j], beta[j], rss);
        if (!(rss > Math.ulp(gram[p][p]) * (p + 2))) return null;
        if (reml) {
            var lower = cholesky.getL();
            for (int j = 0; j < p; j++)
                logDet += 2 * (Math.log(scale[j]) + Math.log(lower.getEntry(j, j)));
        }
        double value = logDet + residualDf * (1 + Math.log(2 * Math.PI)
                + Math.log(rss / residualDf) + 2 * Math.log(scale[p]));
        return Double.isFinite(value) ? new Profile(value, rss, beta, solve.getInverse().getData()) : null;
    }

    private double objective(Factor f) {
        Profile candidate = profile(f);
        return candidate == null ? Double.POSITIVE_INFINITY : candidate.deviance;
    }

    private Factor single(double logVariance) {
        double sd = Math.sqrt(Math.expm1(logVariance));
        return structure == RandomEffect.INTERCEPT ? new Factor(sd, 0, 0) : new Factor(0, sd, 0);
    }

    private Factor optimize() throws IOException {
        Factor best = new Factor(0, 0, 0);
        if (structure != RandomEffect.BOTH) {
            var search = new BrentOptimizer(1e-11, 1e-13);
            var minimum = search.optimize(new MaxEval(250), GoalType.MINIMIZE, new SearchInterval(0, 28, 1),
                    new UnivariateObjectiveFunction(x -> objective(single(x))));
            if (minimum.getPoint() > 27.99) throw unavailable("Unbounded variance ratio. Check residual variation");
            return minimum.getValue() < objective(best) ? single(minimum.getPoint()) : best;
        }
        // Multistart Cholesky coordinates keep the covariance positive semidefinite
        // while allowing either sign of the intercept-slope covariance.
        double value = objective(best);
        boolean converged = false;
        for (double[] start : new double[][] {{1, 0, 1}, {.1, -.4, .2}, {2, 2, 3}}) {
            var search = new SimplexOptimizer(1e-14, 1e-13);
            try {
                var point = search.optimize(new MaxEval(3000), GoalType.MINIMIZE, new InitialGuess(start),
                        new NelderMeadSimplex(new double[] {.25, .5, .5}),
                        new ObjectiveFunction(x -> objective(new Factor(x[0], x[1], x[2]))));
                if (!Double.isFinite(point.getValue())) continue;
                converged = true;
                if (point.getValue() < value) {
                    double[] x = point.getPoint();
                    best = new Factor(x[0], x[1], x[2]);
                    value = point.getValue();
                }
            } catch (org.apache.commons.math3.exception.TooManyEvaluationsException ex) {
                // A different start may still converge.
            }
        }
        if (!converged || Math.max(Math.abs(best.a), Math.hypot(best.b, best.c)) > 1e6)
            throw unavailable("Covariance fit did not stabilize. Check time units and model complexity");
        return best;
    }

    // Equivalent to nlme's one-group inner/outer strata for numeric columns.
    private int[] degrees() {
        var baseline = new HashMap<String,double[]>();
        var varies = new boolean[p];
        var constant = new boolean[p];
        Arrays.fill(constant, true);
        for (Row r : rows) {
            double[] x = baseline.computeIfAbsent(r.subject, k -> r.x);
            for (int j = 0; j < p; j++) {
                double ref = rows.get(0).x[j];
                if (Math.abs(ref == 0 ? r.x[j] : r.x[j] / ref - 1) >= Math.sqrt(Math.ulp(1.0)))
                    constant[j] = false;
                if (x[j] != r.x[j]) varies[j] = true;
            }
        }
        int outer = blocks.size(), inner = rows.size() - outer;
        boolean hasIntercept = false;
        for (int j = 0; j < p; j++) {
            if (constant[j]) hasIntercept = true;
            else if (varies[j]) inner--;
            else outer--;
        }
        if (hasIntercept) {
            if (p > 1) outer--;
        } else inner++;
        int[] result = new int[p];
        for (int j = 0; j < p; j++) result[j] = constant[j] ? Math.max(inner, outer) : varies[j] ? inner : outer;
        return result;
    }

    Fit fit() throws IOException {
        Factor f = optimize();
        Profile best = profile(f);
        if (best == null) throw unavailable("Unstable optimum. Check the response and fixed terms");
        double sigma = Math.sqrt(best.rss / residualDf) * scale[p];
        if (!(sigma > 0 && Double.isFinite(sigma * sigma) && sigma * sigma > 0))
            throw unavailable("Residual variance exceeds numeric range. Rescale the response");
        Map<String,double[]> effects = new LinkedHashMap<>();
        for (Block block : blocks) effects.put(block.id, block.predict(f, best.beta));
        double[] beta = best.beta.clone();
        for (int j = 0; j < p; j++) {
            beta[j] *= scale[p] / scale[j];
            for (int k = 0; k < p; k++) best.inverse[j][k] *= (sigma / scale[j]) * (sigma / scale[k]);
        }
        int parameters = p + (structure == RandomEffect.BOTH ? 4 : 2);
        boolean boundary = switch (structure) {
            case INTERCEPT -> f.a < 1e-5;
            case SLOPE -> f.b < 1e-5;
            case BOTH -> Math.abs(f.a * f.c) < 1e-5 * Math.max(1, f.a*f.a + f.b*f.b + f.c*f.c);
        };
        return new Fit(-.5 * best.deviance, parameters, sigma, beta, best.inverse,
                f.covariance(sigma * sigma, timeScale), effects, degrees(), boundary);
    }
}
