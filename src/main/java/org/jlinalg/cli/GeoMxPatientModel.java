/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import org.apache.commons.math3.analysis.solvers.BrentSolver;
import jdistlib.T;

/** Two independent groups with repeated Gaussian measurements nested within a patient. */
final class GeoMxPatientModel {
    static final class Patient {
        final int group;
        int n;
        double mean, within;
        Patient(int group) { this.group = group; }

        void add(double y) {
            double delta = y - mean;
            mean += delta / ++n;
            within += delta * (y - mean);
        }
    }

    record Fit(String status, double effect, double se, double df, double p,
               double patientVariance, double residualVariance) {
        static Fit missing(String status) {
            return new Fit(status, Double.NaN, Double.NaN, Double.NaN, Double.NaN, Double.NaN, Double.NaN);
        }
    }

    record Sensitivity(double balanced, double minimum, double maximum) {}

    static Sensitivity sensitivity(List<Patient> patients) {
        double[] sum = new double[2];
        int[] count = new int[2];
        for (var patient : patients) {
            sum[patient.group] += patient.mean;
            count[patient.group]++;
        }
        double effect = sum[0] / count[0] - sum[1] / count[1];
        if (count[0] < 2 || count[1] < 2)
            return new Sensitivity(effect, Double.NaN, Double.NaN);
        double low = Double.POSITIVE_INFINITY, high = Double.NEGATIVE_INFINITY;
        for (var patient : patients) {
            int g = patient.group;
            double change = (sum[g] / count[g] - patient.mean) / (count[g] - 1);
            double leaveOneOut = effect + (g == 0 ? change : -change);
            low = Math.min(low, leaveOneOut);
            high = Math.max(high, leaveOneOut);
        }
        return new Sensitivity(effect, low, high);
    }

    private record Profile(double objective, double score, double curvature, double logVarianceSlope,
                           double effect, double factor, double residualVariance) {}

    private final List<Patient> patients;
    private final int residualDf;
    private final double within;
    private GeoMxPatientModel(List<Patient> patients, int observations, double within) {
        this.patients = patients;
        this.residualDf = observations - 2;
        this.within = within;
    }

    static Fit fit(List<Patient> patients) {
        int n = 0;
        double within = 0;
        int[] byGroup = new int[2];
        for (var patient : patients) {
            n += patient.n;
            within += patient.within;
            byGroup[patient.group]++;
        }
        if (byGroup[0] < 2 || byGroup[1] < 2) return Fit.missing("insufficient-patients");
        if (n == patients.size()) return Fit.missing("no-repeated-observations");
        if (within == 0) return Fit.missing("zero-within-patient-variation");
        return new GeoMxPatientModel(patients, n, within).optimize();
    }

    // lambda is the patient-to-residual variance ratio. The patient mean has relative
    // precision n/(1+n*lambda). Orthogonal within-patient residuals keep unit precision.
    private Profile profile(double lambda) {
        double[] weight = new double[2], weight2 = new double[2], weight3 = new double[2];
        double[] mu = new double[2], slopeMoment = new double[2];
        double logDet = 0, trace = 0, trace2 = 0;
        for (var patient : patients) {
            int g = patient.group;
            double w = patient.n / (1 + patient.n * lambda);
            weight[g] += w;
            weight2[g] += w * w;
            weight3[g] += w * w * w;
            mu[g] += w * patient.mean;
            trace += w;
            trace2 += w * w;
            logDet += Math.log1p(patient.n * lambda);
        }
        for (int g = 0; g < 2; g++) mu[g] /= weight[g];
        double rss = within, rssPrime = 0, rssSecond = 0;
        for (var patient : patients) {
            int g = patient.group;
            double w = patient.n / (1 + patient.n * lambda);
            double residual = patient.mean - mu[g];
            double wr = w * residual;
            rss += wr * residual;
            rssPrime -= wr * wr;
            rssSecond += 2 * w * wr * wr;
            slopeMoment[g] += w * wr;
        }
        double factor = 0, factorPrime = 0;
        for (int g = 0; g < 2; g++) {
            rssSecond -= 2 * slopeMoment[g] * slopeMoment[g] / weight[g];
            double a = weight2[g] / weight[g];
            trace -= a;
            trace2 += a * a - 2 * weight3[g] / weight[g];
            logDet += Math.log(weight[g]);
            factor += 1 / weight[g];
            factorPrime += a / weight[g];
        }
        double sigma2 = rss / residualDf;
        double slope = rssPrime / rss;
        return new Profile(residualDf * Math.log(sigma2) + logDet, residualDf * slope + trace,
                residualDf * (rssSecond / rss - slope * slope) - trace2,
                slope + factorPrime / factor, mu[0] - mu[1], factor, sigma2);
    }

    private Fit optimize() {
        Profile best = profile(0);
        double bestRatio = 0, previousLog = 0, previousScore = best.score();
        var solver = new BrentSolver(1e-13, 1e-12);
        // Search on log(1+lambda), refining each downward-then-upward objective minimum.
        for (double x = 0.25; x <= 32; x += 0.25) {
            Profile next = profile(Math.expm1(x));
            if (!Double.isFinite(next.objective())) return Fit.missing("nonfinite-likelihood");
            if (previousScore < 0 && next.score() >= 0) {
                double root = solver.solve(120, z -> profile(Math.expm1(z)).score() * Math.exp(z),
                        previousLog, x);
                double lambda = Math.expm1(root);
                Profile candidate = profile(lambda);
                if (candidate.objective() < best.objective()) {
                    best = candidate;
                    bestRatio = lambda;
                }
            }
            previousLog = x;
            previousScore = next.score();
        }
        if (previousScore <= 0 || !Double.isFinite(best.objective())) return Fit.missing("unresolved-variance-ratio");
        double df = residualDf;
        if (bestRatio > 0) {
            // In coordinates (lambda, log(sigma2/profileSigma2)) the observed
            // REML information is diagonal. Delta method on Var(DF-R) gives Satterthwaite df.
            double h = best.curvature();
            if (!(h > 0)) return Fit.missing("nonpositive-reml-curvature");
            df = 1 / (1.0 / residualDf + best.logVarianceSlope() * best.logVarianceSlope() / h);
        }
        double residual = best.residualVariance(), se = Math.sqrt(residual * best.factor());
        double p = 2 * T.cumulative(-Math.abs(best.effect() / se), df, true, false);
        if (!(df > 0 && se > 0 && Double.isFinite(se) && Double.isFinite(p)))
            return Fit.missing("undefined-inference");
        return new Fit(bestRatio == 0 ? "boundary-zero-patient-variance" : "ok", best.effect(),
                se, df, p, bestRatio * residual, residual);
    }
}
