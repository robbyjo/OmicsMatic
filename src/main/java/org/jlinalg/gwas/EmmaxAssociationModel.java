/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.gwas;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.QRDecomposition;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.special.Beta;

/** Quantitative-trait REML and generalized least squares using the 07Mar2010 EMMAX profile. */
public final class EmmaxAssociationModel {
    public record NullFit(double logLikelihood, double residualOnlyLogLikelihood, double delta,
                          double geneticVariance, double residualVariance, double pseudoHeritability) {}
    public record Test(double beta, double standardError, double pValue, boolean estimable) {}

    private final NullFit fit;
    private final double[][] directions;
    private final double[] transformedResponse;
    private final double[] weights;

    private EmmaxAssociationModel(NullFit fit, double[][] directions, double[] response, double[] weights) {
        this.fit = fit;
        this.directions = directions;
        this.transformedResponse = response;
        this.weights = weights;
    }

    public NullFit nullFit() { return fit; }

    /** Inputs contain the same complete-phenotype samples in the same order. Design includes any intercept. */
    public static EmmaxAssociationModel fit(double[] y, double[][] design, double[][] kinship) {
        int n = y.length;
        if (n < 3 || design.length != n || kinship.length != n || design[0].length == 0)
            throw new IllegalArgumentException("Supply aligned phenotype, covariate and kinship matrices");
        int q = design[0].length;
        int residualDimensions = n - q;
        if (residualDimensions < 2) throw new IllegalArgumentException("Too few samples for the covariates and marker");
        for (int i = 0; i < n; i++) {
            if (design[i].length != q || kinship[i].length != n || !Double.isFinite(y[i]))
                throw new IllegalArgumentException("Check the dimensions and complete phenotype values");
            for (double x : design[i]) if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite covariate");
            for (double x : kinship[i]) if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite kinship value");
        }

        RealMatrix k = new Array2DRowRealMatrix(kinship, true);
        double centerTrace = 0;
        for (int i = 0; i < n; i++) {
            k.addToEntry(i, i, 1e-10);
            for (int j = 0; j < i; j++) {
                double a = k.getEntry(i, j), b = k.getEntry(j, i);
                if (Math.abs(a - b) > 1e-6) throw new IllegalArgumentException("Kinship matrix must be symmetric");
                k.setEntry(i, j, (a + b) / 2);
                k.setEntry(j, i, (a + b) / 2);
            }
        }
        for (int i = 0; i < n; i++) {
            centerTrace += k.getEntry(i, i);
            for (int j = 0; j < n; j++) centerTrace -= k.getEntry(i, j) / n;
        }
        RealMatrix x = new Array2DRowRealMatrix(design, false);
        QRDecomposition qr = new QRDecomposition(x);
        RealMatrix r = qr.getR();
        for (int i = 0; i < q; i++) {
            double columnNorm = x.getColumnVector(i).getNorm();
            if (Math.abs(r.getEntry(i, i)) <= n * Math.ulp(1.0) * columnNorm)
                throw new IllegalArgumentException("Remove linearly dependent covariates");
        }
        // In an orthonormal complement of X the restricted likelihood is an ordinary Gaussian likelihood.
        RealMatrix complement = qr.getQ().getSubMatrix(0, n - 1, q, n - 1);
        RealMatrix restricted = complement.transpose().multiply(k).multiply(complement);
        restricted = restricted.add(restricted.transpose()).scalarMultiply(0.5);
        EigenDecomposition eigen = new EigenDecomposition(restricted);
        double[] lambda = eigen.getRealEigenvalues();
        double[][] directions = complement.multiply(eigen.getV()).transpose().getData();
        double[] eta = new double[residualDimensions];
        for (int i = 0; i < eta.length; i++) {
            if (lambda[i] < -1e-8) throw new IllegalArgumentException("Kinship has a negative residual-space eigenvalue");
            eta[i] = dot(directions[i], y);
        }
        double rss = dot(eta, eta);
        if (!(rss > Math.pow(n * Math.ulp(1.0), 2) * dot(y, y)) || !Double.isFinite(rss))
            throw new IllegalArgumentException("Phenotype has no usable residual variance after fitting covariates");
        Profile profile = new Profile(lambda, eta);
        double logDelta = profile.optimum();
        double delta = Math.exp(logDelta);
        double[] weights = new double[lambda.length];
        double weightedRss = 0;
        for (int i = 0; i < weights.length; i++) {
            weights[i] = 1.0 / (lambda[i] + delta);
            weightedRss += eta[i] * eta[i] * weights[i];
        }
        double vg = weightedRss / residualDimensions;
        double residualOnly = 0.5 * residualDimensions * (Math.log(residualDimensions / (2 * Math.PI * rss)) - 1);
        NullFit fit = new NullFit(profile.likelihood(logDelta), residualOnly, delta, vg, vg * delta,
            centerTrace / (centerTrace + (n - 1) * delta));
        return new EmmaxAssociationModel(fit, directions, eta, weights);
    }

    /** Test an allele-2 dosage or quantitative predictor after mean imputation among phenotyped samples. */
    public Test test(double[] dosage) {
        if (dosage.length != directions[0].length) throw new IllegalArgumentException("Marker sample count differs from null fit");
        for (double x : dosage) if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite dosage after imputation");
        double[] marker = new double[weights.length];
        double information = 0, covariance = 0, maxWeight = 0;
        for (int i = 0; i < marker.length; i++) {
            marker[i] = dot(directions[i], dosage);
            information += weights[i] * marker[i] * marker[i];
            covariance += weights[i] * marker[i] * transformedResponse[i];
            maxWeight = Math.max(maxWeight, weights[i]);
        }
        double tolerance = Math.pow(dosage.length * Math.ulp(1.0), 2) * maxWeight * dot(dosage, dosage);
        if (information <= tolerance) return new Test(Double.NaN, Double.NaN, 1, false);
        double beta = covariance / information;
        double rss = 0;
        for (int i = 0; i < marker.length; i++) {
            double residual = transformedResponse[i] - beta * marker[i];
            rss += weights[i] * residual * residual;
        }
        int df = weights.length - 1;
        double se = Math.sqrt(rss / (df * information));
        double t = beta / se;
        double p = Double.isNaN(t) ? 1 : Beta.regularizedBeta(df / (df + t * t), 0.5 * df, 0.5);
        return new Test(beta, se, p, true);
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i] * b[i];
        return sum;
    }

    private record Profile(double[] lambda, double[] eta) {
        double likelihood(double logDelta) {
            double delta = Math.exp(logDelta), weighted = 0, logDet = 0;
            for (int i = 0; i < lambda.length; i++) {
                double variance = lambda[i] + delta;
                weighted += eta[i] * eta[i] / variance;
                logDet += Math.log(variance);
            }
            int n = lambda.length;
            return 0.5 * (n * (Math.log(n / (2 * Math.PI * weighted)) - 1) - logDet);
        }

        double derivative(double logDelta) {
            double delta = Math.exp(logDelta), weighted = 0, squared = 0, trace = 0;
            for (int i = 0; i < lambda.length; i++) {
                double inverse = 1 / (lambda[i] + delta);
                double term = eta[i] * eta[i] * inverse;
                weighted += term;
                squared += term * inverse;
                trace += inverse;
            }
            return 0.5 * (lambda.length * squared / weighted - trace);
        }

        double optimum() {
            double[] gradient = new double[101];
            for (int i = 0; i <= 100; i++) gradient[i] = derivative(-10 + 0.2 * i);
            double best = Double.NaN, bestLikelihood = Double.NEGATIVE_INFINITY;
            if (gradient[0] < 1e-10) {
                best = -10;
                bestLikelihood = likelihood(best);
            }
            // The original beta release tests its second grid derivative for the upper endpoint.
            if (gradient[1] > -1e-10 && likelihood(10) > bestLikelihood) {
                best = 10;
                bestLikelihood = likelihood(best);
            }
            for (int i = 0; i < 100; i++) {
                if (gradient[i] <= 0 || gradient[i + 1] >= 0) continue;
                double low = -10 + 0.2 * i, high = -10 + 0.2 * (i + 1);
                double width;
                do {
                    width = (high - low) / 2;
                    double middle = low + width;
                    double score = derivative(middle);
                    if (score <= 0) high = middle;
                    else low = middle;
                    if (score == 0) break;
                } while (width >= 1e-4);
                double ll = likelihood(high);
                if (ll > bestLikelihood) {
                    best = high;
                    bestLikelihood = ll;
                }
            }
            if (!Double.isFinite(best)) throw new IllegalArgumentException("No finite REML optimum on the original EMMAX grid");
            return best;
        }
    }
}
