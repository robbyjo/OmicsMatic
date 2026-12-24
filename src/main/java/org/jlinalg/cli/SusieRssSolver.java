/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.BrentOptimizer;
import org.apache.commons.math3.optim.univariate.SearchInterval;
import org.apache.commons.math3.optim.univariate.UnivariateObjectiveFunction;

/** Known-n, unit residual variance RSS. Follows the susieR 0.14.2 sufficient-statistics path. */
final class SusieRssSolver {
    private SusieRssSolver() {}

    static final double ACTIVE = 1e-9;
    private static final double EPS = Math.sqrt(Math.ulp(1.0));
    private static final double LOG_CONSTANT = 0.5 * Math.log(2 * Math.PI);

    record Settings(double n, int effects, double variance, boolean estimate, double tol, int maxIterations,
                    double coverage, double minCorr) {
        Settings {
            if (!Double.isFinite(n) || n <= 2) throw new IllegalArgumentException("Use a finite sample size above 2");
            if (effects < 1 || maxIterations < 1) throw new IllegalArgumentException("Require positive effects and iterations");
            if (!(variance >= 0 && variance <= 1)) throw new IllegalArgumentException("Prior variance must be in [0,1]");
            if (!(tol > 0) || !Double.isFinite(tol)) throw new IllegalArgumentException("Require positive finite convergence tolerance");
            if (!(coverage > 0 && coverage < 1)) throw new IllegalArgumentException("Coverage must be between 0 and 1, exclusive");
            if (!(minCorr >= 0 && minCorr <= 1)) throw new IllegalArgumentException("Minimum absolute correlation must be in [0,1]");
        }
    }

    /** Effect and variant indices are zero based internally. */
    record Region(int index, int[] members, double coverage, double mass, double minimum, double mean, double median) {}
    record Fit(double[] pip, double[] mean, Effect[] effects, double[] elbo, List<Region> regions, double minEigenvalue) {}

    static final class Effect {
        double variance, evidence, kl;
        final double[] alpha, mu, mu2, lbf, contribution, fitted;
        Effect(int p, double initial) {
            variance = initial;
            alpha = new double[p];
            mu = new double[p];
            mu2 = new double[p];
            lbf = new double[p];
            contribution = new double[p];
            fitted = new double[p];
        }
    }

    private static double finite(double value) {
        if (!Double.isFinite(value))
            throw new IllegalArgumentException("Nonfinite RSS calculation. Check sample size, LD and summary statistics");
        return value;
    }

    private static double[] logPriors(double[] weights, int p, List<String> warnings) {
        double[] log = new double[p];
        if (weights == null) {
            Arrays.fill(log, Math.log(1.0 / p + EPS));
            return log;
        }
        if (weights.length != p) throw new IllegalArgumentException("Prior weights must match the variant count");
        double total = Arrays.stream(weights).sum();
        if (!(total > 0) || !Double.isFinite(total)) throw new IllegalArgumentException("Require a finite positive prior total");
        int zero = 0;
        for (int j = 0; j < p; j++) {
            if (weights[j] < 0) throw new IllegalArgumentException("Negative prior weight");
            if (weights[j] == 0) zero++;
            // The original SER adds this offset after normalizing priors, including zeros.
            log[j] = Math.log(weights[j] / total + EPS);
        }
        if (zero != 0) warnings.add("WARNING. " + zero + " zero prior weights. susieR 0.14.2 adds sqrt(machine epsilon) to "
                + "all normalized weights. A zero weight does not exclude a variant. Filter inputs explicitly to exclude variants.");
        return log;
    }

    /** A single-effect regression uses common sampling variance because all LD diagonal entries are 1. */
    private static final class Regression {
        final double d, se2;
        final double[] logPrior, beta, logNull, scratch, residual;

        Regression(double d, double[] logPrior) {
            this.d = d;
            this.se2 = 1 / d;
            this.logPrior = logPrior;
            beta = new double[logPrior.length];
            logNull = new double[beta.length];
            scratch = new double[beta.length];
            residual = new double[beta.length];
        }

        void prepare(double[] rhs, double[] fitted) {
            double se = Math.sqrt(se2);
            double logSe = Math.log(se);
            for (int j = 0; j < beta.length; j++) {
                residual[j] = rhs[j] - fitted[j];
                beta[j] = se2 * residual[j];
                double z = beta[j] / se;
                logNull[j] = finite(-(LOG_CONSTANT + 0.5 * z * z + logSe));
            }
        }

        double evidence(double v, Effect result) {
            double sd = Math.sqrt(v + se2), logSd = Math.log(sd);
            double max = Double.NEGATIVE_INFINITY;
            for (int j = 0; j < beta.length; j++) {
                double z = beta[j] / sd;
                double bf = -(LOG_CONSTANT + 0.5 * z * z + logSd) - logNull[j];
                if (result != null) result.lbf[j] = bf;
                scratch[j] = bf + logPrior[j];
                max = Math.max(max, scratch[j]);
            }
            double sum = 0, correction = 0;
            for (int j = 0; j < beta.length; j++) {
                double w = Math.exp(scratch[j] - max);
                double next = sum + w;
                correction += Math.abs(sum) >= w ? (sum - next) + w : (w - next) + sum;
                sum = next;
                if (result != null) result.alpha[j] = w;
            }
            sum += correction;
            if (result != null) for (int j = 0; j < beta.length; j++) result.alpha[j] /= sum;
            return finite(max + Math.log(sum));
        }

        double optimize(double old) {
            // Match the interval and starting point of R optim(method="Brent") on log variance.
            double start = -30 + 45 * (3 - Math.sqrt(5)) / 2;
            var best = new BrentOptimizer(EPS, EPS / 3).optimize(
                    new MaxEval(256), new UnivariateObjectiveFunction(x -> -evidence(Math.exp(x), null)),
                    GoalType.MINIMIZE, new SearchInterval(-30, 15, start));
            double v = Math.exp(best.getPoint());
            if (evidence(v, null) < evidence(old, null)) v = old;
            return evidence(0, null) >= evidence(v, null) ? 0 : v;
        }

        void update(Effect e, boolean optimize) {
            if (optimize) e.variance = optimize(e.variance);
            e.evidence = evidence(e.variance, e);
            double var = e.variance == 0 ? 0 : 1 / (1 / e.variance + d);
            double linear = 0, second = 0;
            for (int j = 0; j < beta.length; j++) {
                double m = var * residual[j];
                e.mu[j] = m;
                e.mu2[j] = var + m * m;
                e.contribution[j] = m * e.alpha[j];
                linear += e.contribution[j] * residual[j];
                second += d * (e.alpha[j] * e.mu2[j]);
            }
            e.kl = finite(-e.evidence + linear - 0.5 * second);
        }
    }

    // Cache each effect's matrix product so removing it on the next pass costs O(p).
    private static void product(double[][] ld, double d, double[] b, double[] result) {
        Arrays.fill(result, 0);
        for (int j = 0; j < b.length; j++) {
            if (b[j] == 0) continue;
            double[] col = ld[j]; // the LD input has been checked and made exactly symmetric
            for (int i = 0; i < b.length; i++) result[i] += (d * col[i]) * b[j];
        }
    }

    private static double objective(Effect[] effects, double n, double[] rhs, double[] fitted) {
        double d = n - 1, linear = 0, quadratic = 0, individual = 0, second = 0, kl = 0;
        for (Effect e : effects) kl += e.kl;
        for (int j = 0; j < rhs.length; j++) {
            double beta = 0;
            for (Effect e : effects) {
                beta += e.contribution[j];
                individual += e.contribution[j] * e.fitted[j];
                second += d * e.alpha[j] * e.mu2[j];
            }
            linear += beta * rhs[j];
            quadratic += beta * fitted[j];
        }
        double er2 = d - 2 * linear + quadratic - individual + second;
        return finite(-n * LOG_CONSTANT - 0.5 * er2 - kl);
    }

    static Fit solve(SusieRssInput data, Settings settings, List<String> warnings) {
        int p = data.ids().size();
        int l = Math.min(settings.effects, p);
        if (l != settings.effects) warnings.add("Reduced the effect count to the number of variants (" + l + "), as in susieR.");
        double[][] ld = data.ld();
        var eigen = new EigenDecomposition(new Array2DRowRealMatrix(ld, false));
        double smallest = finite(Arrays.stream(eigen.getRealEigenvalues()).min().orElseThrow());
        if (smallest < -1e-8) throw new IllegalArgumentException("LD is not positive semidefinite (minimum eigenvalue "
                + smallest + "). Recheck correlations and variant order. No LD correction was applied");
        if (smallest <= 1e-8) warnings.add("LD is singular or nearly singular. Verify variant redundancy and panel consistency. "
                + "The fit uses the supplied correlations without eigenvalue truncation.");
        double d = settings.n - 1;
        double[] rhs = new double[p], fitted = new double[p];
        double maxZ = 0;
        for (int j = 0; j < p; j++) {
            double z = data.z()[j];
            double adjusted = finite(Math.sqrt(d / finite(z * z + settings.n - 2)) * z);
            rhs[j] = finite(Math.sqrt(d) * adjusted);
            maxZ = Math.max(maxZ, Math.abs(adjusted));
        }
        Regression regression = new Regression(d, logPriors(data.priorWeights(), p, warnings));
        Effect[] effects = new Effect[l];
        for (int k = 0; k < l; k++) effects[k] = new Effect(p, settings.variance);
        double[] elbo = new double[settings.maxIterations];
        for (int iteration = 0; iteration < elbo.length; iteration++) {
            for (Effect e : effects) {
                for (int j = 0; j < p; j++) fitted[j] -= e.fitted[j];
                regression.prepare(rhs, fitted);
                regression.update(e, settings.estimate);
                product(ld, d, e.contribution, e.fitted);
                for (int j = 0; j < p; j++) fitted[j] += e.fitted[j];
            }
            for (Effect e : effects) if (e.variance > 100 * maxZ * maxZ)
                throw new IllegalArgumentException("Prior variance failed the susieR size check. Inspect LD, sample size and summary statistics");
            elbo[iteration] = objective(effects, settings.n, rhs, fitted);
            if (iteration > 0 && elbo[iteration] - elbo[iteration - 1] < settings.tol) {
                if (elbo[iteration] < elbo[iteration - 1] - 1e-6)
                    warnings.add("WARNING. The final objective decreased. Review elbo.tsv and check LD consistency.");
                return summarize(effects, ld, Arrays.copyOf(elbo, iteration + 1), settings, smallest, warnings);
            }
        }
        throw new IllegalArgumentException("IBSS did not converge in " + settings.maxIterations
                + " iterations. Check LD and summary consistency with rss-diagnostic before increasing --max-iterations");
    }

    private static Fit summarize(Effect[] effects, double[][] ld, double[] elbo, Settings settings,
                                 double smallest, List<String> warnings) {
        int p = ld.length;
        double[] pip = new double[p], mean = new double[p];
        Arrays.fill(pip, 1);
        for (Effect e : effects) {
            if (e.variance <= ACTIVE) continue;
            for (int j = 0; j < p; j++) {
                pip[j] *= 1 - e.alpha[j];
                mean[j] += e.contribution[j];
            }
        }
        for (int j = 0; j < p; j++) pip[j] = 1 - pip[j];
        var sets = sets(effects, ld, settings.coverage, settings.minCorr, warnings);
        if (sets.isEmpty()) warnings.add("No credible sets passed the variance, duplication and purity filters. "
                + "Review effects.tsv and pip.tsv. No retained set does not imply a null association.");
        return new Fit(pip, mean, effects, elbo, sets, smallest);
    }

    static List<Region> sets(Effect[] effects, double[][] ld, double coverage, double minCorr, List<String> warnings) {
        var seen = new HashSet<BitSet>();
        var claimed = new ArrayList<Double>();
        var retained = new ArrayList<Region>();
        for (int k = 0; k < effects.length; k++) {
            Effect e = effects[k];
            Integer[] order = new Integer[ld.length];
            for (int i = 0; i < ld.length; i++) order[i] = i;
            Arrays.sort(order, Comparator.comparingDouble((Integer j) -> e.alpha[j]).reversed());
            BitSet members = new BitSet();
            double mass = 0;
            for (int j : order) {
                members.set(j);
                mass += e.alpha[j];
                if (mass >= coverage) break;
            }
            // Deduplication in susieR precedes masking inactive effects.
            if (!seen.add(members) || e.variance <= ACTIVE) continue;
            int[] ids = members.stream().toArray();
            claimed.add(mass);
            if (ids.length == 1) {
                retained.add(new Region(k, ids, mass, mass, 1, 1, 1));
                continue;
            }
            double[] correlations = new double[ids.length * (ids.length - 1) / 2];
            int pos = 0;
            for (int i = 1; i < ids.length; i++)
                for (int j = 0; j < i; j++)
                    correlations[pos++] = Math.abs(ld[ids[i]][ids[j]]);
            Arrays.sort(correlations);
            if (correlations[0] < minCorr) continue;
            double median = (correlations[(pos - 1) / 2] + correlations[pos / 2]) / 2;
            retained.add(new Region(k, ids, mass, mass, correlations[0], Arrays.stream(correlations).average().orElseThrow(), median));
        }
        // In 0.14.2 the ordering of pure sets indexes the pre-purity coverage vector.
        // Always supply the actual member mass alongside that literal reference field.
        for (int i = 0; i < retained.size(); i++) {
            Region r = retained.get(i);
            double reported = claimed.get(i);
            if (Math.abs(reported - r.mass) > 1e-12)
                warnings.add("WARNING. Effect " + (r.index + 1) + " has different reported coverage and member mass after "
                        + "purity filtering in susieR 0.14.2. Use member_mass in sets.tsv for the retained variants.");
            retained.set(i, new Region(r.index, r.members, reported, r.mass, r.minimum, r.mean, r.median));
        }
        retained.sort(Comparator.comparingDouble(Region::minimum).reversed());
        return List.copyOf(retained);
    }
}
