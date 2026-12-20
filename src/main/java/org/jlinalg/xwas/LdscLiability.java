/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.xwas;

import jdistlib.Normal;
import java.util.Objects;

/**
 * Observed to liability scale for LDSC summary estimates with fixed prevalences.
 * A quantitative trait stays on its original scale. No regression, inference of
 * case fractions, or truncation of an unconstrained estimate is performed.
 */
public final class LdscLiability {
    private static final LdscLiability QUANTITATIVE = new LdscLiability(1);
    private final double factor;

    private LdscLiability(double factor) {
        if (!(factor > 0) || !Double.isFinite(factor))
            throw new IllegalArgumentException("Liability factor exceeds numerical capacity");
        this.factor = factor;
    }

    public static LdscLiability quantitative() { return QUANTITATIVE; }

    /** P is the sample case fraction. K is the population prevalence. */
    public static LdscLiability binary(double p, double k) {
        if (!(p > 0 && p < 1 && k > 0 && k < 1))
            throw new IllegalArgumentException("Use sample and population fractions strictly between zero and one");
        // Use the upper tail directly. Subtracting a rare prevalence from one can round to one.
        double threshold = Normal.quantile(k, 0, 1, false, false);
        double logDensity = Normal.density(threshold, 0, 1, true);
        double logFactor = 2 * (Math.log(k) + Math.log1p(-k) - logDensity)
                - Math.log(p) - Math.log1p(-p);
        return new LdscLiability(Math.exp(logFactor));
    }

    /** Multiplier for observed SNP heritability and its standard error. */
    public double factor() { return factor; }

    public record Estimate(double value, double standardError) {
        public Estimate {
            if (!Double.isFinite(value) || !Double.isFinite(standardError) || standardError < 0)
                throw new IllegalArgumentException("Supply a finite estimate and finite nonnegative standard error");
        }
    }

    public Estimate heritability(double h2, double se) {
        return scale(h2, se, factor);
    }

    /** Each trait contributes its own square-root multiplier, including unity for a quantitative trait. */
    public double covarianceFactor(LdscLiability other) {
        return Math.sqrt(factor) * Math.sqrt(Objects.requireNonNull(other).factor);
    }

    public Estimate covariance(LdscLiability other, double geneticCovariance, double se) {
        return scale(geneticCovariance, se, covarianceFactor(other));
    }

    private static Estimate scale(double value, double se, double multiplier) {
        Estimate observed = new Estimate(value, se);
        return new Estimate(product(observed.value(), multiplier), product(observed.standardError(), multiplier));
    }

    private static double product(double x, double multiplier) {
        double y = x * multiplier;
        if (!Double.isFinite(y) || (x != 0 && y == 0))
            throw new IllegalArgumentException("Converted value exceeds numerical capacity");
        return y;
    }
}
