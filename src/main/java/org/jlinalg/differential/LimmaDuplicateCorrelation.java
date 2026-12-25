/* SPDX-License-Identifier: GPL-3.0-or-later
 * Based on limma 3.68.5 duplicateCorrelation and statmod 1.5.3
 * mixedModel2Fit and glmgam.fit (Gordon Smyth). See limma-block.md.
 */
package org.jlinalg.differential;

import java.util.Arrays;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.MatrixUtils;
import static org.jlinalg.differential.LimmaLinearFit.width;

/** Complete-data REML estimates for one random intercept per subject. */
public final class LimmaDuplicateCorrelation {
    private LimmaDuplicateCorrelation() {}

    /** Arrays follow the input feature order. Undefined estimates are NaN. */
    public record Result(double consensus, double[] correlations, double[] fisherZ,
                         String[] status, int excluded, String warning) {}

    /** Estimate one correlation for the full feature family, trimming each Fisher tail. */
    public static Result estimate(double[][] expression, double[][] design, double[][] weights,
                                  String[] ids, double trim) {
        int n = width(expression, "expression"), p = width(design, "design");
        int genes = expression.length;
        LimmaBlock blocks = new LimmaBlock(ids, 0);
        if (n != design.length || n != blocks.samples() || n <= p)
            throw new IllegalArgumentException("Match design and block rows to samples and allow residual df");
        if (!(trim >= 0 && trim <= .5))
            throw new IllegalArgumentException("Set --trim between 0 and 0.5 per tail");
        if (weights != null) {
            if (weights.length != genes || width(weights, "weights") != n)
                throw new IllegalArgumentException("Match weights to the expression matrix");
            for (double[] row : weights) for (double w : row)
                if (w < 1e-15) throw new IllegalArgumentException("Blocked fits need weights of at least 1e-15");
        }
        ExpressionQr qr = new ExpressionQr(design, false);
        if (qr.rank() != p) throw new IllegalArgumentException("Design must have full column rank");
        if (blocks.maxSize() == 1)
            return zero(genes, "SINGLETON", "Each sample has its own block. Check pairing.");
        if (blocks.blocks() == 1)
            throw new IllegalArgumentException("Need more than one subject to estimate correlation");
        // As in model.matrix(~factor(block)), omit the first level.
        if (encoded(blocks, qr))
            return zero(genes, "IN_DESIGN", "The design already encodes the block factor. Check subject terms.");
        if (n - p <= 2 || blocks.blocks() >= n - 1)
            throw new IllegalArgumentException("Estimation needs at least 3 residual df and two repeat observations");
        if (n - p > 2000)
            throw new IllegalArgumentException("Above 2000 residual df, estimate with limma and supply --correlation");
        Spectrum shared = weights == null ? new Spectrum(blocks, qr) : null;
        double[] rho = new double[genes], z = new double[genes];
        String[] status = new String[genes];
        double lower = .01 - 1.0 / (blocks.maxSize() - 1);
        int excluded = 0;
        for (int i = 0; i < genes; i++) {
            double[] y = expression[i].clone();
            Spectrum model = shared;
            if (weights != null) {
                // statmod scales the response and fixed effects, leaving Z unchanged.
                double[][] x = new double[n][p];
                for (int j = 0; j < n; j++) {
                    double root = Math.sqrt(weights[i][j]);
                    y[j] *= root;
                    for (int k = 0; k < p; k++) x[j][k] = design[j][k] * root;
                }
                ExpressionQr weighted = new ExpressionQr(x, false);
                if (weighted.rank() != p)
                    throw new IllegalArgumentException("Weighted design loses rank at feature " + (i + 1));
                model = new Spectrum(blocks, weighted);
            }
            Components fit = model.fit(y);
            double raw = fit.block / (fit.residual + fit.block);
            if (Double.isNaN(raw)) {
                rho[i] = z[i] = Double.NaN;
                excluded++;
                status[i] = "UNDEFINED";
            } else {
                rho[i] = Math.max(lower, Math.min(.99, raw));
                z[i] = .5 * (Math.log1p(rho[i]) - Math.log1p(-rho[i]));
                status[i] = fit.status + (rho[i] == raw ? "" : "_CLIPPED");
            }
        }
        if (excluded == genes)
            throw new IllegalArgumentException("No defined correlations. Check residual variation and pairing");
        double[] sorted = Arrays.stream(z).filter(Double::isFinite).sorted().toArray();
        int cut = trim == .5 ? (sorted.length - 1) / 2 : (int)(sorted.length * trim);
        double center = Arrays.stream(sorted, cut, sorted.length - cut).average().orElseThrow();
        return new Result(Math.tanh(center), rho, z, status, excluded, null);
    }

    private static Result zero(int genes, String reason, String message) {
        String[] states = new String[genes];
        Arrays.fill(states, reason);
        return new Result(0, new double[genes], new double[genes], states, 0,
                message + " Using zero within-block correlation.");
    }

    private static boolean encoded(LimmaBlock b, ExpressionQr qr) {
        for (int k = 1; k < b.blocks(); k++) {
            double[] column = b.indicator(k);
            qr.solve(column, false);
            for (int i = qr.rank(); i < column.length; i++)
                if (Math.abs(column[i]) >= 1e-8) return false;
        }
        return true;
    }

    private record Components(double residual, double block, String status) {}
    private static final Components UNDEFINED = new Components(Double.NaN, Double.NaN, "UNDEFINED");

    // Project Z into the residual coordinates of X. The eigenvalues of
    // (Q2' Z)(Q2' Z)' are the squared singular values, including the null space.
    private static final class Spectrum {
        private final ExpressionQr qr;
        private final double[][] rotation;
        private final double[] d;
        private final boolean iterate;

        Spectrum(LimmaBlock b, ExpressionQr qr) {
            this.qr = qr;
            int p = qr.rank(), m = b.samples() - p;
            double[][] gram = new double[m][m];
            for (int k = 0; k < b.blocks(); k++) {
                double[] z = b.indicator(k);
                qr.solve(z, false);
                for (int i = 0; i < m; i++) {
                    if (z[p+i] == 0) continue;
                    for (int j = 0; j <= i; j++) gram[i][j] += z[p+i] * z[p+j];
                }
            }
            for (int i = 0; i < m; i++)
                for (int j = 0; j < i; j++) gram[j][i] = gram[i][j];
            var eig = new EigenDecomposition(MatrixUtils.createRealMatrix(gram));
            d = eig.getRealEigenvalues();
            rotation = eig.getVT().getData();
            int positive = 0;
            double tolerance = Math.ulp(Math.max(1, d[0])) * m;
            for (int i = 0; i < m; i++) {
                if (d[i] < tolerance) d[i] = 0;
                if (d[i] > 1e-15) positive++;
            }
            double mean = Arrays.stream(d).average().orElseThrow();
            double ss = 0;
            for (double v : d) ss += (v - mean) * (v - mean);
            iterate = positive > 1 && ss / (m - 1) > 1e-15;
        }

        Components fit(double[] y) {
            qr.solve(y, false);
            double[] squares = new double[d.length];
            for (int i = 0; i < d.length; i++) {
                double sum = 0;
                for (int j = 0; j < d.length; j++) sum += rotation[i][j] * y[qr.rank()+j];
                squares[i] = sum * sum;
            }
            double mean = Arrays.stream(d).average().orElseThrow();
            double avg = Arrays.stream(squares).average().orElseThrow();
            double cross = 0, ss = 0;
            for (int i = 0; i < d.length; i++) {
                double delta = d[i] - mean;
                cross += delta * (squares[i] - avg);
                ss += delta * delta;
            }
            // lm.fit drops the second component when centering eliminates its rank.
            double norm2 = ss + d.length * mean * mean;
            if (!(ss > 0 && ss >= 1e-14 * norm2 && avg > 0 && Double.isFinite(avg)))
                return UNDEFINED;
            double slope = cross / ss, intercept = avg - slope * mean;
            if (!iterate) return new Components(intercept, slope, "MOMENTS");
            for (double v : d) {
                if (intercept + slope * v < 0) return gamma(d, squares, avg, 0);
            }
            return gamma(d, squares, intercept, slope);
        }
    }

    // Gamma identity-link fit with the statmod information floor, Levenberg
    // damping and stopping criteria used by duplicateCorrelation(maxit=20).
    private static Components gamma(double[] d, double[] y, double a, double b) {
        double lambda = 0, dev = deviance(d, y, a, b);
        for (int iteration = 1; iteration <= 21; iteration++) {
            double max = Math.max(a + b * d[0], a + b * d[d.length-1]);
            double floor = max * max / 1000;
            double h00 = 0, h01 = 0, h11 = 0, g0 = 0, g1 = 0;
            for (int i = 0; i < y.length; i++) {
                double mu = a + b * d[i], weight = 1 / Math.max(floor, mu * mu);
                double error = (y[i] - mu) * weight;
                h00 += weight;
                h01 += d[i] * weight;
                h11 += d[i] * d[i] * weight;
                g0 += error;
                g1 += error * d[i];
            }
            if (iteration == 1) lambda = (h00 + h11) / 4;
            double info = Math.max(h00, h11);
            if (!Double.isFinite(info) || !(lambda > 0)) return UNDEFINED;
            for (int step = 1; ; step++) {
                double l00 = Math.sqrt(h00 + lambda), l10 = h01 / l00;
                double l11 = Math.sqrt(h11 + lambda - l10 * l10);
                double u = g0 / l00;
                double db = ((g1 - l10 * u) / l11) / l11;
                double da = (u - l10 * db) / l00;
                double next = deviance(d, y, a + da, b + db);
                double high = Math.max(a + da + (b + db) * d[0], a + da + (b + db) * d[d.length-1]);
                boolean small = high > 0 && next / high < 1e-15;
                // Exact zero squares can make both deviances infinite.
                // statmod still accepts the step when they compare equal.
                if (next <= dev || small) {
                    a += da;
                    b += db;
                    dev = next;
                    if (lambda / info > 1e15) return new Components(a, b, "DAMPING_LIMIT");
                    if (step == 1) lambda /= 10;
                    if (g0 * da + g1 * db < 1e-6 || small) return new Components(a, b, "OK");
                    break;
                }
                if (lambda / info > 1e15) return new Components(a, b, "DAMPING_LIMIT");
                lambda *= 2;
            }
        }
        return new Components(a, b, "ITERATION_LIMIT");
    }

    private static double deviance(double[] d, double[] y, double a, double b) {
        double sum = 0;
        for (int i = 0; i < y.length; i++) {
            double mu = a + b * d[i];
            if (mu < 0) return Double.POSITIVE_INFINITY;
            if (mu < 1e-15 && y[i] < 1e-15) continue;
            sum += (y[i] - mu) / mu - Math.log(y[i] / mu);
        }
        return 2 * sum;
    }
}
