/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.mr;

import jdistlib.Normal;
import java.util.Set;

/** Paired ELPD differences and the directional CAUSE sharing-versus-causal test. */
public final class CauseComparison {
    public record Estimate(double delta, double se, double z) {}

    public static final class Paired {
        private long count;
        private double mean;
        private double deviations;
        private double total;

        public void add(double delta) {
            if (!Double.isFinite(delta)) throw new IllegalArgumentException("Nonfinite pointwise ELPD");
            count++;
            double change = delta - mean;
            mean += change / count;
            deviations += change * (delta - mean);
            total += delta;
        }

        public Estimate estimate() {
            if (count < 2) throw new IllegalArgumentException("Paired ELPD requires two or more observations");
            double se = Math.sqrt(count * deviations / (count - 1));
            return new Estimate(total, se, total / se);
        }
    }

    /** The null model participates in ELPD tables but has no CAUSE causal-over-sharing P value. */
    public static double causalP(String model1, String model2, double z) {
        var models = Set.of("null", "sharing", "causal");
        if (!models.contains(model1) || !models.contains(model2) || model1.equals(model2))
            throw new IllegalArgumentException("Expected two distinct CAUSE models: " + model1 + ", " + model2);
        if (model1.equals("null") || model2.equals("null")) return Double.NaN;
        return Normal.cumulative(z, 0, 1, model1.equals("sharing"), false);
    }

    private CauseComparison() {}
}
