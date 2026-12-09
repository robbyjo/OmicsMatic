/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.ChiSquare;
import jdistlib.accelerator.ComputeBackend;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.glm.Glm;
import org.jlinalg.glm.GlmFamilies;
import org.jlinalg.glm.GlmOptions;
import org.jlinalg.internal.MatrixOps;

/** Diploid additive case/control observed-data likelihood conditional on genotype probabilities. */
final class SnptestLikelihood {
    record Fit(double logLikelihood, double[] coefficients, double[] covariance) {
        double se(int i) { return Math.sqrt(covariance[i * coefficients.length + i]); }
    }
    record Data(double[][] design, double[] outcome, double[][] probability, double[] carrier) {}
    record Evaluation(double value, double[] score, double[] information, double[] completeInformation) {}
    static final class FitFailure extends Exception {
        private static final long serialVersionUID = 1L;
        FitFailure(String message) { super(message); }
    }

    private SnptestLikelihood() {}

    static Fit baseline(Data data, ComputeBackend backend) throws FitFailure {
        int p = data.design()[0].length;
        try {
            var fit = Glm.fit(data.outcome(), data.design(), GlmFamilies.binomial(), null, null,
                    GlmOptions.defaults(), BackendPolicy.CPU);
            if (!fit.converged() || fit.rank() != p) throw new FitFailure("NULL_UNIDENTIFIABLE");
            double[] beta = fit.coefficients();
            if (!Double.isFinite(fit.logLikelihood()) || !Arrays.stream(beta).allMatch(Double::isFinite)) {
                throw new FitFailure("NULL_NONFINITE");
            }
            for (double se : fit.standardErrors()) {
                if (!(se > 0 && se < 1e6)) throw new FitFailure("NULL_UNIDENTIFIABLE");
            }
            // A separated logistic fit can meet a deviance-based IRLS stopping tolerance while
            // its finite coefficient is still moving by a full log-odds unit per Newton step.
            Evaluation checked = evaluate(data, beta, true);
            double[] correction = backend.dpotrf(checked.information(), p).solve(checked.score(), 1);
            if (!Arrays.stream(correction).allMatch(v -> Double.isFinite(v) && Math.abs(v) < 1e-4)) {
                throw new FitFailure("NULL_NONCONVERGED_OR_SEPARATED");
            }
            return new Fit(checked.value(), beta, fit.covariance());
        } catch (RuntimeException e) {
            throw new FitFailure("NULL_UNIDENTIFIABLE");
        }
    }

    static Fit extend(Data data, Fit reduced, boolean interaction, ComputeBackend backend) throws FitFailure {
        if (!fullExpectedRank(data,reduced,interaction,backend)) throw new FitFailure("NONREGULAR_NULL_DOSAGE_RANK");
        int p = data.design()[0].length + (interaction ? 2 : 1);
        double[] beta = Arrays.copyOf(reduced.coefficients(), p);
        // The first start is the exact nested fit. Extra starts check for a better solution
        // on the nonconcave observed likelihood when genotype probabilities are uncertain.
        Fit best = null;
        for (double start : new double[]{0, -1, 1}) {
            double[] initial = beta.clone();
            initial[p - 1] = start;
            Fit candidate = maximize(data, initial, backend);
            if (candidate != null && (best == null || candidate.logLikelihood() > best.logLikelihood())) best = candidate;
        }
        if (best == null) throw new FitFailure("NONCONVERGED_OR_UNIDENTIFIABLE");
        if (best.logLikelihood() < reduced.logLikelihood() - 1e-7) throw new FitFailure("NESTED_FIT_DECREASED");
        return best;
    }

    /**
     * For a Bernoulli genotype mixture the expected Fisher information is the outer
     * product of the derivative of marginal P(case) divided by P(case)P(control).
     * Rank of the stacked weighted derivatives tests regularity at the reduced fit.
     */
    static boolean fullExpectedRank(Data data, Fit reduced, boolean interaction, ComputeBackend backend) {
        int n=data.design().length, base=data.design()[0].length, p=base+(interaction ? 2 : 1);
        if (n<p) return false;
        double[] beta=reduced.coefficients(), rows=new double[Math.multiplyExact(n,p)], scales=new double[p];
        double genetic=beta.length>base ? beta[base] : 0;
        for (int i=0;i<n;i++) {
            double eta=0;
            for (int j=0;j<base;j++) eta+=data.design()[i][j]*beta[j];
            double success=0, failure=0, weight=0, genotypeWeight=0;
            for (int g=0;g<3;g++) {
                double linear=eta+g*genetic, small=Math.exp(-Math.abs(linear));
                double pp=(linear<0 ? small : 1)/(1+small), qq=(linear<0 ? 1 : small)/(1+small);
                double gp=data.probability()[i][g];
                success+=gp*pp; failure+=gp*qq;
                double curvature=gp*pp*qq;
                weight+=curvature; genotypeWeight+=g*curvature;
            }
            if (!(success>0 && failure>0 && weight>0)) return false;
            double denom=Math.sqrt(success)*Math.sqrt(failure);
            for (int j=0;j<p;j++) {
                double derivative=j<base ? weight*data.design()[i][j] : genotypeWeight;
                if (j>base) derivative*=data.carrier()[i];
                rows[i*p+j]=derivative/denom;
                scales[j]=Math.max(scales[j],Math.abs(rows[i*p+j]));
            }
        }
        for (double scale:scales) if (!(scale>0 && Double.isFinite(scale))) return false;
        for (int i=0;i<n;i++) for (int j=0;j<p;j++) rows[i*p+j]/=scales[j];
        return backend.dgeqp3(rows,n,p).rank()==p;
    }

    static double likelihoodRatio(Fit reduced, Fit full) {
        return Math.max(0, 2 * (full.logLikelihood() - reduced.logLikelihood()));
    }

    static double tail(double lr, int df) {
        return ChiSquare.cumulative(lr, df, false, false);
    }

    private static Fit maximize(Data data, double[] beta, ComputeBackend backend) {
        int p = beta.length;
        for (int iter = 0; iter < 120; iter++) {
            Evaluation cur = evaluate(data, beta, true);
            if (!Double.isFinite(cur.value())) return null;
            double[] delta;
            boolean observed = true;
            try {
                delta = backend.dpotrf(cur.information(), p).solve(cur.score(), 1);
            } catch (RuntimeException singular) {
                observed = false;
                try {
                    delta = backend.dpotrf(cur.completeInformation(), p).solve(cur.score(), 1);
                } catch (RuntimeException unidentifiable) {
                    return null;
                }
            }
            double largest = Arrays.stream(delta).map(Math::abs).max().orElseThrow();
            double slope = 0;
            for (int j = 0; j < p; j++) slope += cur.score()[j] * delta[j];
            if (!Double.isFinite(largest) || !Double.isFinite(slope)) return null;
            if (observed && largest < 2e-7 && slope >= 0 && slope < 1e-8) {
                double[] covariance;
                try {
                    covariance = backend.dpotrf(cur.information(), p).solve(MatrixOps.identity(p), p);
                } catch (RuntimeException singular) {
                    return null;
                }
                for (int j = 0; j < p; j++) {
                    double variance = covariance[j * p + j];
                    if (!(variance > 0 && variance < 1e12)) return null;
                }
                return new Fit(cur.value(), beta, covariance);
            }
            if (!(slope > 0)) return null;
            double step = Math.min(1, 4 / Math.max(1, largest));
            double[] trial = beta.clone();
            boolean accepted = false;
            for (int backtrack = 0; backtrack < 30; backtrack++, step *= 0.5) {
                for (int j = 0; j < p; j++) trial[j] = beta[j] + step * delta[j];
                double value = evaluate(data, trial, false).value();
                double rounding = 8 * Math.ulp(Math.max(1, Math.abs(cur.value())));
                if (value + rounding >= cur.value() + 1e-4 * step * slope) {
                    accepted = true;
                    break;
                }
            }
            if (!accepted) return null;
            beta = trial;
        }
        return null;
    }

    static Evaluation evaluate(Data data, double[] beta, boolean derivatives) {
        int base = data.design()[0].length, p = beta.length;
        boolean interaction = p == base + 2;
        double[] score = derivatives ? new double[p] : null;
        double[] info = derivatives ? new double[p * p] : null;
        double[] complete = derivatives ? new double[p * p] : null;
        double total = 0;
        double[] logTerm = new double[3], residual = new double[3], weight = new double[3];
        double[] scoreMoment = new double[2], completeMoment = new double[3], infoMoment = new double[3];
        for (int i = 0; i < data.outcome().length; i++) {
            double[] x = data.design()[i], gp = data.probability()[i];
            double eta = 0;
            for (int j = 0; j < base; j++) eta += x[j] * beta[j];
            double carrier = interaction ? data.carrier()[i] : 0;
            double slope = p == base ? 0 : beta[base] + (interaction ? carrier * beta[base + 1] : 0);
            double max = Double.NEGATIVE_INFINITY;
            for (int g = 0; g < 3; g++) {
                double linear = eta + g * slope;
                double signed = data.outcome()[i] == 1 ? linear : -linear;
                double logSuccess = -Math.max(0, -signed) - Math.log1p(Math.exp(-Math.abs(signed)));
                logTerm[g] = gp[g] == 0 ? Double.NEGATIVE_INFINITY : Math.log(gp[g]) + logSuccess;
                max = Math.max(max, logTerm[g]);
                if (derivatives) {
                    double ez = Math.exp(-Math.abs(linear));
                    double small = ez / (1 + ez), large = 1 / (1 + ez);
                    double positive = linear < 0 ? small : large, negative = linear < 0 ? large : small;
                    residual[g] = data.outcome()[i] == 1 ? negative : -positive;
                    weight[g] = positive * negative;
                }
            }
            double sum = 0;
            for (int g = 0; g < 3; g++) sum += Math.exp(logTerm[g] - max);
            total += max + Math.log(sum);
            if (!derivatives) continue;
            // Louis' observed information is E[complete information] minus the
            // posterior covariance of complete-data scores for this participant.
            Arrays.fill(scoreMoment, 0);
            Arrays.fill(completeMoment, 0);
            Arrays.fill(infoMoment, 0);
            for (int g = 0; g < 3; g++) {
                if (gp[g] == 0) continue;
                double posterior = Math.exp(logTerm[g] - max) / sum;
                double scoreWeight = posterior * residual[g];
                scoreMoment[0] += scoreWeight;
                scoreMoment[1] += scoreWeight * g;
                double informationWeight = posterior * (weight[g] - residual[g] * residual[g]);
                double completeWeight = posterior * weight[g];
                for (int moment = 0; moment < 3; moment++) {
                    infoMoment[moment] += informationWeight;
                    completeMoment[moment] += completeWeight;
                    informationWeight *= g;
                    completeWeight *= g;
                }
            }
            infoMoment[0] += scoreMoment[0]*scoreMoment[0];
            infoMoment[1] += scoreMoment[0]*scoreMoment[1];
            infoMoment[2] += scoreMoment[1]*scoreMoment[1];
            for (int j = 0; j < p; j++) {
                int jPower = j < base ? 0 : 1;
                double jFactor = j < base ? x[j] : j == base ? 1 : carrier;
                score[j] += jFactor*scoreMoment[jPower];
                for (int k = 0; k <= j; k++) {
                    int power = jPower + (k < base ? 0 : 1);
                    double kFactor = k < base ? x[k] : k == base ? 1 : carrier;
                    double factor = jFactor*kFactor;
                    info[j*p+k] += infoMoment[power]*factor;
                    complete[j*p+k] += completeMoment[power]*factor;
                }
            }
        }
        if (derivatives) {
            for (int j = 0; j < p; j++) for (int k = 0; k < j; k++) {
                info[k * p + j] = info[j * p + k];
                complete[k * p + j] = complete[j * p + k];
            }
        }
        return new Evaluation(total, score, info, complete);
    }
}
