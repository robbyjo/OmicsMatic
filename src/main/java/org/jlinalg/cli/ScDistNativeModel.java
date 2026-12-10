/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.F;
import jdistlib.Normal;
import jdistlib.rng.RandomEngine;
import java.util.*;

/** Projected-coefficient inference in scDist tag v1.1.5, after the per-PC models. */
final class ScDistNativeModel {
    static final int POSTERIOR_DRAWS = 10_000;
    static final int NULL_DRAWS = 100_000;

    record Pc(int index, double beta, double se, double df) {}
    record Observed(double squared, double se, double w, double wMax, boolean varianceClipped) {}
    record Result(Observed observed, double median, double lower, double upper, double pSum, double pMax,
                  double[] priorWeights, AshrComponent[] priorComponents) {}

    private ScDistNativeModel() {}

    static Observed observed(List<Pc> pcs, boolean truncate) {
        double squared = 0, variance = 0, sum = 0, max = 0;
        for (Pc pc : pcs) {
            double v = pc.se * pc.se;
            double debiased = pc.beta * pc.beta - v;
            squared += debiased;
            // This is the expression in tag v1.1.5, including the second power of SE in the final term.
            variance += 4 * debiased * v + 2 * v;
            double z = pc.beta / pc.se;
            double w = z * z;
            sum += w;
            max = Math.max(max, w);
        }
        if (!Double.isFinite(squared) || !Double.isFinite(variance) || !Double.isFinite(sum))
            throw new IllegalArgumentException("The coefficients or standard errors exceed the representable range of the scDist statistics");
        return new Observed(truncate ? Math.max(0, squared) : squared, Math.sqrt(Math.max(0, variance)), sum, max, variance < 0);
    }

    static Result summarize(List<Pc> pcs, boolean truncate, RandomEngine random, Map<String,Object> diagnostics) {
        Observed obs = observed(pcs, truncate);
        List<AshrModel.Effect> effects = pcs.stream()
                .map(pc -> new AshrModel.Effect(Integer.toString(pc.index), pc.beta, pc.se)).toList();
        AshrModel.Prior prior = AshrModel.fit(effects, Map.of(), diagnostics);
        double[] norms = new double[POSTERIOR_DRAWS];
        for (Pc pc : pcs) {
            double[] cumulative = posteriorWeights(prior, pc);
            for (int i = 0; i < norms.length; i++) {
                double u = random.nextDouble();
                int k = 0;
                while (k + 1 < cumulative.length && u >= cumulative[k]) k++;
                double draw = drawUniformComponent(prior.components()[k], pc, random);
                norms[i] = Math.hypot(norms[i], draw);
            }
        }
        Arrays.sort(norms);
        double[] sums = new double[NULL_DRAWS], maxima = new double[NULL_DRAWS];
        for (Pc pc : pcs) {
            for (int i = 0; i < sums.length; i++) {
                double draw = F.random(1, pc.df, random);
                if (Double.isNaN(draw)) throw new IllegalArgumentException("Undefined F draw for PC " + pc.index);
                sums[i] += draw;
                maxima[i] = Math.max(maxima[i], draw);
            }
        }
        return new Result(obs, quantile(norms, .5), quantile(norms, .025), quantile(norms, .975),
                tail(sums, obs.w), tail(maxima, obs.wMax), prior.weights(), prior.components());
    }

    private static double[] posteriorWeights(AshrModel.Prior prior, Pc pc) {
        double[] cumulative = new double[prior.weights().length];
        double max = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < cumulative.length; i++) {
            double logWeight = Math.log(prior.weights()[i]) + prior.components()[i].logLikelihood(pc.beta, pc.se);
            cumulative[i] = logWeight;
            max = Math.max(max, logWeight);
        }
        if (!Double.isFinite(max)) throw new IllegalArgumentException("No finite ASH component likelihood for PC " + pc.index);
        double sum = 0;
        for (int i = 0; i < cumulative.length; i++) {
            sum += Math.exp(cumulative[i]-max);
            cumulative[i] = sum;
        }
        for (int i = 0; i < cumulative.length; i++) cumulative[i] /= sum;
        return cumulative;
    }

    /** Conditional distribution for a uniform prior interval and a Gaussian observation. */
    private static double drawUniformComponent(AshrComponent c, Pc pc, RandomEngine rng) {
        if (c.point()) return c.first();
        double a = (c.first()-pc.beta)/pc.se, b = (c.second()-pc.beta)/pc.se;
        boolean reflect = a >= 0;
        double lower = reflect ? -b : a, upper = reflect ? -a : b;
        double lo = Normal.cumulative(lower, 0, 1, true, true);
        double hi = Normal.cumulative(upper, 0, 1, true, true);
        double u = rng.nextDouble();
        // Convex combination of endpoint CDFs on a log scale also covers the far left tail.
        double logP = hi + Math.log(u + (1-u)*Math.exp(lo-hi));
        double z = Normal.quantile(logP, 0, 1, true, true);
        double draw = pc.beta + pc.se * (reflect ? -z : z);
        if (!Double.isFinite(draw)) throw new IllegalArgumentException("Truncated-normal posterior is out of numerical range for PC " + pc.index);
        return Math.max(c.first(), Math.min(c.second(), draw));
    }

    static double tail(double[] draws, double value) {
        long above = 0;
        for (double draw : draws) if (draw > value) above++;
        return (above+1.)/(draws.length+1.);
    }

    static double quantile(double[] sorted, double probability) {
        double h = (sorted.length-1) * probability;
        int i = (int)h;
        if (i+1 == sorted.length) return sorted[i];
        return sorted[i] + (h-i)*(sorted[i+1]-sorted[i]);
    }
}
