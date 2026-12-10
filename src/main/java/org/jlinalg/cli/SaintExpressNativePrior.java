/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.function.DoubleUnaryOperator;

/**
 * Bounded one-dimensional, feasible-simplex specialization of the COBYLA trust
 * region used by SAINTexpress 3.6.1. The objective is minimized. Attribution
 * and the optimizer permission notice accompany this class in the JAR.
 */
final class SaintExpressNativePrior {
    private SaintExpressNativePrior() {}
    private static final double LOWER = -15, UPPER = 15;
    private static final double FTOL = 0.0001;

    static double minimize(double initial, DoubleUnaryOperator objective) {
        double radius = (UPPER - LOWER) / 4;
        if (UPPER > initial && UPPER - initial < radius) radius = 0.75 * (UPPER - initial);
        if (LOWER < initial && initial - LOWER < radius) radius = 0.75 * (initial - LOWER);
        double best = initial;
        double side = best + radius <= UPPER ? radius : -radius;
        double inverse = 1 / side;
        double value = objective.applyAsDouble(best);
        double other = objective.applyAsDouble(best + side);
        double lastCheck = Double.POSITIVE_INFINITY;
        long seed = 3;  // One parameter and two bound constraints.
        int evaluations = 2;
        boolean repair = false;
        while (evaluations < 100 && radius > 0) {
            if (other < value) {
                best += side;
                side = -side;
                inverse = -inverse;
                double oldValue = value;
                value = other;
                other = oldValue;
            }
            double gradient = (other - value) * inverse;
            double extent = Math.abs(side);
            double altitude = 1 / Math.sqrt(inverse * inverse);
            boolean wellShaped = altitude >= 0.25 * radius && extent <= 2.1 * radius;
            if (repair && !wellShaped) {
                seed = (1103515245L * seed + 12345) & 0xffffffffL;
                double scale = 0.01 + 0.99 * seed / 4294967295.0;
                double direction = gradient == 0 ? side : -gradient;
                double displacement = Math.copySign(0.5 * radius * altitude * Math.abs(inverse), direction) * scale;
                if (best + displacement < LOWER || best + displacement > UPPER) displacement = -displacement;
                if (best + displacement < LOWER || best + displacement > UPPER) displacement *= 0.5;
                if (displacement == 0 || best + displacement == best) break;
                side = displacement;
                inverse /= inverse * side;
                other = objective.applyAsDouble(best + side);
                evaluations++;
                repair = false;
                continue;
            }
            repair = false;
            // Use the original normalized direction. Replacing this expression
            // by sign(-gradient)*radius changes vertices near the stopping value.
            double direction = gradient == 0 ? 0 : -1 / gradient;
            double squared = radius * radius;
            double unconstrained = direction == 0 ? 0 : (squared / Math.sqrt(direction * direction * squared)) * direction;
            if (!Double.isFinite(unconstrained)) break;
            double step = Math.max(LOWER - best, Math.min(UPPER - best, unconstrained));
            boolean fullStep = step == unconstrained && gradient != 0;
            double trial = value;
            if ((fullStep || Math.abs(step) >= 0.5 * radius) && best + step != best) {
                trial = objective.applyAsDouble(best + step);
                evaluations++;
                double improvement = value - trial;
                double predicted = -gradient * step;
                double leverage = Math.abs(step * inverse);
                boolean replace = leverage > (improvement > 0 ? 0 : 1);
                double newExtent = improvement > 0 ? Math.abs(step - side) : extent;
                if ((leverage * altitude >= 0.25 * radius || leverage >= 1) && newExtent > 1.1 * radius) replace = true;
                if (replace) {
                    side = step;
                    inverse /= inverse * side;
                    other = trial;
                    if (improvement > 0 && improvement >= 0.1 * predicted) {
                        if (wellShaped && improvement >= 0.9 * predicted && improvement <= 1.1 * predicted) radius *= 2;
                        continue;
                    }
                }
            }
            if (!wellShaped) {
                repair = true;
                continue;
            }
            double checked = fullStep ? trial : value;
            if (checked < lastCheck && lastCheck - checked < FTOL) break;
            lastCheck = checked;
            radius *= 0.5;
            if (best + radius == best && best - radius == best) break;
        }
        return best;
    }
}
