/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.settest;

import jdistlib.Cauchy;

/** Equal-weight CCT used for combining gene masks by the Meta-SAIGE v1.0 publication release. */
public final class MetaSaigeCct {
    private MetaSaigeCct() {}

    public record Result(double pValue, boolean exactOneFallback, boolean overflow) {}

    public static Result combine(double[] probabilities) {
        if (probabilities == null || probabilities.length == 0)
            throw new IllegalArgumentException("At least one observed mask P value is required");
        double minimum = 1;
        boolean hasOne = false;
        for (double p : probabilities) {
            if (!Double.isFinite(p) || p < 0 || p > 1)
                throw new IllegalArgumentException("Mask P values must be finite and within [0,1]");
            minimum = Math.min(minimum, p);
            hasOne |= p == 1;
        }
        if (minimum == 0) return new Result(0, false, false);
        if (hasOne) return new Result(Math.min(1, minimum * probabilities.length), true, false);

        // R sums small and ordinary terms separately in extended precision, then adds two doubles.
        double weight = 1.0 / probabilities.length;
        RLongDoubleSum small = new RLongDoubleSum();
        RLongDoubleSum ordinary = new RLongDoubleSum();
        for (double p : probabilities) {
            if (p < 1e-16) small.add((weight / p) / Math.PI);
            else ordinary.add(weight * Math.tan((0.5 - p) * Math.PI));
        }
        double statistic = small.value() + ordinary.value();
        double pValue = statistic > 1e15 ? (1 / statistic) / Math.PI
                : 1 - Cauchy.cumulative(statistic, 0, 1, true, false);
        return new Result(pValue, false, !Double.isFinite(statistic));
    }
}
