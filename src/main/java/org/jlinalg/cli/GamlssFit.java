/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.Normal;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.GamlssData.*;

/** Rigby-Stasinopoulos updates for linear predictors with unit weights. */
final class GamlssFit {
    private static final double TOL = 0.001;
    private static final double EPS = Math.ulp(1.0);
    private static final double POISSON_LIMIT = 1e-4;
    private final List<Row> rows;
    private final boolean survival, poisson;
    private final Design x, z;
    private final List<Step> history = new ArrayList<>();

    record Step(int cycle, double deviance, int locationSteps, int scaleSteps) {}
    private record Block(double[] values, double[] beta, RealMatrix qrVariance, int steps) {}
    record Result(List<Step> history, Design x, Design z, double[] beta, double[] mu, double[] sigma,
                  double deviance, RealMatrix variance, boolean qr, boolean boundary) {}

    GamlssFit(GamlssData data, String family, String ref) throws IOException {
        rows = data.rows();
        survival = family.equals("logno-rc");
        poisson = family.equals("poisson");
        x = data.design(false, ref);
        z = poisson ? null : data.design(true, ref);
    }

    private double logDensity(Row row, double mu, double sigma) {
        double y = row.y();
        if (survival) {
            double logY = Math.log(y);
            return row.event() ? Normal.density(logY, mu, sigma, true) - logY
                    : Normal.cumulative(logY, mu, sigma, false, true);
        }
        if (poisson || sigma < POISSON_LIMIT) return jdistlib.Poisson.density(y, mu, true);
        return jdistlib.NegBinomial.density_mu(y, 1 / sigma, mu, true);
    }

    private double deviance(double[] mu, double[] sigma) throws IOException {
        double sum = 0;
        for (int i = 0; i < rows.size(); i++) sum -= 2 * logDensity(rows.get(i), mu[i], sigma[i]);
        if (!Double.isFinite(sum)) throw new IOException("Nonfinite deviance. Check extreme predictors and scale");
        return sum;
    }

    // Derivative with respect to log dispersion. Use the integer digamma recurrence
    // for small counts to avoid subtracting almost equal digamma values.
    private static double dispersionScore(double y, double mu, double sigma) {
        double h = mu * sigma;
        if (y > 10000) {
            double a = 1 / sigma;
            double d = org.apache.commons.math3.special.Gamma.digamma(a + y)
                    - org.apache.commons.math3.special.Gamma.digamma(a);
            return (Math.log1p(h) - d) * a + (y - mu) / (1 + h);
        }
        double delta = h < 1e-5 ? h * h * (-0.5 + h * (1.0 / 3 - h / 4)) : Math.log1p(h) - h;
        double score = delta / sigma - (y - mu) * h / (1 + h);
        for (int j = 1; j < (int) y; j++) score += j * sigma / (1 + j * sigma);
        return score;
    }

    private static double linkInverse(double value) throws IOException {
        double x = Math.max(EPS, Math.exp(value));
        if (!Double.isFinite(x)) throw new IOException("Predictor overflow. Rescale the model or simplify the design");
        return x;
    }

    private Block update(boolean scale, double[] mu, double[] sigma) throws IOException {
        double[][] design = (scale ? z : x).x();
        int n = rows.size(), p = design[0].length;
        boolean log = scale || !survival;
        double before = deviance(mu, sigma);
        double[] values = (scale ? sigma : mu).clone();
        if (scale) sigma = values;
        else mu = values;
        double[] eta = log ? Arrays.stream(values).map(Math::log).toArray() : values.clone();
        for (int iter = 1; iter <= 50; iter++) {
            double[][] weighted = new double[n][p];
            double[] target = new double[n];
            for (int i = 0; i < n; i++) {
                Row row = rows.get(i);
                double m = mu[i], s = sigma[i], score, weight;
                if (survival) {
                    // Analytic scores avoid a zero finite-difference step for log(time)=0.
                    double u = (Math.log(row.y()) - m) / s;
                    double tail = row.event() ? u : Math.exp(Normal.density(u, 0, 1, true)
                            - Normal.cumulative(u, 0, 1, false, true));
                    score = scale ? u * tail - (row.event() ? 1 : 0) : tail / s;
                    weight = scale ? 2 : 1 / (s * s);
                } else if (scale) {
                    score = dispersionScore(row.y(), m, s);
                    weight = score * score;
                } else {
                    score = (row.y() - m) / (1 + m * s);
                    weight = m / (1 + m * s);
                }
                double deriv = log ? values[i] : 1;
                weight = Math.max(1e-10, Math.min(1e10, Math.max(weight, 1e-15 * deriv * deriv)));
                double root = Math.sqrt(weight);
                target[i] = root * (eta[i] + score / weight);
                if (!Double.isFinite(target[i])) throw new IOException("Nonfinite working response. Check scales");
                for (int j = 0; j < p; j++) weighted[i][j] = design[i][j] * root;
            }
            RealMatrix a = new Array2DRowRealMatrix(weighted, false);
            QRDecomposition qr = new QRDecomposition(a);
            RealMatrix r = qr.getR().getSubMatrix(0, p - 1, 0, p - 1);
            for (int j = 0; j < p; j++)
                if (!(Math.abs(r.getEntry(j, j)) > 1e-10 * a.getColumnVector(j).getNorm()))
                    throw new IOException("Rank deficient design. Remove redundant predictor " + (scale ? z : x).terms().get(j));
            double[] beta = qr.getSolver().solve(new ArrayRealVector(target, false)).toArray();
            double[] proposal = new Array2DRowRealMatrix(design, false).operate(beta);
            double next = 0;
            for (int half = 0; half <= 5; half++) {
                if (half > 0) for (int i = 0; i < n; i++) proposal[i] = (proposal[i] + eta[i]) / 2;
                for (int i = 0; i < n; i++) values[i] = log ? linkInverse(proposal[i]) : proposal[i];
                next = deviance(mu, sigma);
                if (iter == 1 || (half == 0 ? next <= before : before - next > TOL)) break;
            }
            if (Math.abs(next - before) <= TOL) {
                var ri = new LUDecomposition(r, 1e-18).getSolver().getInverse();
                // Preserve the final weighted fit separately from step-halved fitted values.
                return new Block(values, beta, ri.multiply(ri.transpose()), iter);
            }
            before = next;
            eta = proposal;
        }
        throw new IOException("Inner scoring did not converge in 50 steps. Review model and dispersion");
    }

    Result fit() throws IOException {
        int n = rows.size();
        double[] mu = rows.stream().mapToDouble(r -> survival ? Math.log(r.y()) : r.y()).toArray();
        double avg = Arrays.stream(mu).average().orElseThrow();
        double variance = Arrays.stream(mu).map(y -> (y - avg) * (y - avg)).sum() / (n - 1);
        if (survival && variance == 0) throw new IOException("Survival times need positive variation");
        for (int i = 0; i < n; i++) mu[i] = (mu[i] + avg) / 2;
        double[] sigma = new double[n];
        if (!poisson) Arrays.fill(sigma, survival ? Math.sqrt(variance) : Math.max(0.1, (variance - avg) / (avg * avg)));
        double before = deviance(mu, sigma);
        for (int cycle = 1; cycle <= 20; cycle++) {
            Block m = update(false, mu, sigma);
            mu = m.values;
            Block s = poisson ? null : update(true, mu, sigma);
            if (s != null) sigma = s.values;
            double next = deviance(mu, sigma);
            history.add(new Step(cycle, next, m.steps, s == null ? 0 : s.steps));
            if (Math.abs(before - next) < TOL) return finish(m, s, mu, sigma, next);
            before = next;
        }
        throw new IOException("RS did not converge in 20 cycles. Review the model and scale predictors");
    }

    private Result finish(Block m, Block s, double[] mu, double[] sigma, double dev) throws IOException {
        int p = m.beta.length, q = s == null ? 0 : s.beta.length;
        double[] beta = Arrays.copyOf(m.beta, p + q);
        if (s != null) System.arraycopy(s.beta, 0, beta, p, q);
        boolean boundary = !poisson && !survival && Arrays.stream(sigma).anyMatch(v -> v < POISSON_LIMIT);
        RealMatrix cov = null;
        if (!boundary) {
            try {
                cov = new CholeskyDecomposition(hessian(beta), 1e-10, 1e-12).getSolver().getInverse();
            } catch (NonPositiveDefiniteMatrixException ignored) {
                // The last weighted QR supplies conditional variances if the Hessian fails.
            }
        }
        boolean qr = cov == null;
        if (qr) {
            cov = new Array2DRowRealMatrix(p + q, p + q);
            cov.setSubMatrix(m.qrVariance.getData(), 0, 0);
            if (s != null) cov.setSubMatrix(s.qrVariance.getData(), p, p);
        }
        for (int i = 0; i < p + q; i++) {
            double v = cov.getEntry(i, i);
            if (!Double.isFinite(v) || v <= 0) throw new IOException("Invalid covariance. Review identifiability");
        }
        return new Result(List.copyOf(history), x, z, beta, mu, sigma, dev, cov, qr, boundary);
    }

    private static double dot(double[] row, double[] coefficients, int offset) {
        double sum = 0;
        for (int j = 0; j < row.length; j++) sum += row[j] * coefficients[offset + j];
        return sum;
    }

    private double loss(double[] beta, int a, double da, int b, double db) throws IOException {
        double[] shifted = beta.clone();
        shifted[a] += da;
        shifted[b] += db;
        double total = 0;
        for (int i = 0; i < rows.size(); i++) {
            double eta = dot(x.x()[i], shifted, 0);
            double sigma = poisson ? 0 : linkInverse(dot(z.x()[i], shifted, x.terms().size()));
            total -= logDensity(rows.get(i), survival ? eta : linkInverse(eta), sigma);
        }
        if (!Double.isFinite(total)) throw new IOException("Nonfinite likelihood difference. Check predictor scales");
        return total;
    }

    // The default optimHess differentiates a central-difference gradient, including on the diagonal.
    private RealMatrix hessian(double[] beta) throws IOException {
        double h = 0.001;
        double[][] result = new double[beta.length][beta.length];
        for (int i = 0; i < beta.length; i++) for (int j = 0; j <= i; j++)
            result[i][j] = result[j][i] = ((loss(beta, i, h, j, h) - loss(beta, i, h, j, -h))
                    - (loss(beta, i, -h, j, h) - loss(beta, i, -h, j, -h))) / (4 * h * h);
        return new Array2DRowRealMatrix(result, false);
    }
}
