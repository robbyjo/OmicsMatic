/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.meta;

import java.util.Objects;
import jdistlib.ChiSquare;

/**
 * Explicit GWAMA 2.2.2 compatibility calculations for a complete, already aligned
 * set of study effects. This is separate from the general meta-analysis API:
 * GWAMA's polynomial association-p approximation and fixed 1.96 interval are
 * intentional here. It is not a normal-tail implementation for general use.
 *
 * <p>Inputs must contain every declared contributing study. This class neither
 * harmonizes alleles nor silently removes missing/nonfinite studies. File parsing,
 * cohort selection, genomic-control estimation, sex models and author recipes
 * require separate workflow contracts. The official source archive has SHA-256
 * {@value #ORIGINAL_SOURCE_SHA256}; its version command reports 2.2.2 whereas its
 * analysis-log label is the stale string 2.1.</p>
 */
public final class GwamaMath {
    public static final String ORIGINAL_SOURCE_SHA256 =
        "f0e1f9d4bb739aa344ee7215c76d79ea22302bc18f7f318598ca95486f89ae8a";
    public enum Model { FIXED_EFFECT, DERSIMONIAN_LAIRD }

    /**
     * GWAMA's reported quantities, with heterogeneity always from the fixed fit.
     * Single-study I2 can be NaN, as in the original. A zero approximate p value
     * has an infinite negative log and sets pValueUnderflow; it is never repaired.
     * OR transforms are provided separately and can overflow for otherwise valid
     * quantitative effects; check oddsRatioOverflow before interpreting them.
     */
    public record Result(int studies, Model model, double beta, double standardError,
        double lower95Beta, double upper95Beta, double z, double pValue, double negativeLog10P,
        double q, double qPValue, double iSquared, double tauSquared,
        double oddsRatio, double oddsRatioStandardError, double lower95OddsRatio,
        double upper95OddsRatio, boolean pValueUnderflow, boolean oddsRatioOverflow) { }

    private GwamaMath() { }

    /** P074 inflates an SE only when the supplied study LDSC intercept exceeds 1. */
    public static double inflateStandardError(double standardError, double ldscIntercept) {
        positive(standardError, "Standard error"); finite(ldscIntercept, "LDSC intercept");
        double adjusted = ldscIntercept > 1.0 ? standardError * Math.sqrt(ldscIntercept) : standardError;
        arithmetic(adjusted, "LDSC-adjusted standard error");
        return adjusted;
    }

    /** Caller supplies the explicitly selected aggregate MAF; it is not inferred from GWAMA EAF. */
    public static boolean retainP074(double maf, int contributingStudies) {
        finite(maf, "MAF");
        if (maf < 0 || maf > 0.5 || contributingStudies < 0)
            throw new IllegalArgumentException("MAF must be in [0,0.5] and study count nonnegative");
        return contributingStudies > (maf >= 0.001 ? 1 : 3);
    }

    /** Literal P074 sensitivity boundary; no BH adjustment or rounded 0.0002 substitution. */
    public static boolean randomSensitivityP074(double reportedHeterogeneityQValue) {
        finite(reportedHeterogeneityQValue, "Reported heterogeneity q value");
        if (reportedHeterogeneityQValue < 0 || reportedHeterogeneityQValue > 1)
            throw new IllegalArgumentException("Reported heterogeneity q value must be in [0,1]");
        return reportedHeterogeneityQValue < 0.05 / 261.0;
    }

    /** Original binary input uses OR and its lower 95% limit; the upper limit is not averaged. */
    public static double logOddsStandardError(double oddsRatio, double lower95OddsRatio) {
        positive(oddsRatio, "Odds ratio"); positive(lower95OddsRatio, "Lower95 odds ratio");
        if (lower95OddsRatio >= oddsRatio)
            throw new IllegalArgumentException("Lower95 odds ratio must be strictly below odds ratio");
        double se = (Math.log(oddsRatio) - Math.log(lower95OddsRatio)) / 1.96;
        arithmetic(se, "Log-odds standard error");
        if (se <= 0) throw new ArithmeticException("Log-odds standard error lost positive precision; no result");
        return se;
    }

    public static Result fit(double[] effects, double[] standardErrors, Model model) {
        return fit(effects, standardErrors, model, 1.0);
    }

    /**
     * Fits every supplied aligned effect in source order. Output lambda, when
     * greater than 1, adjusts the association p value only, as in GWAMA: beta, SE,
     * z and intervals remain unchanged. This argument does not estimate lambda
     * and must not be substituted for P074's study-level LDSC SE inflation.
     */
    public static Result fit(double[] effects, double[] standardErrors, Model model, double outputLambda) {
        Objects.requireNonNull(effects, "effects"); Objects.requireNonNull(standardErrors, "standardErrors");
        Objects.requireNonNull(model, "model"); finite(outputLambda, "Output lambda");
        if (effects.length == 0 || effects.length != standardErrors.length)
            throw new IllegalArgumentException("One nonempty complete aligned effect/SE population is required");
        double sumW = 0, sumW2 = 0, sumWB = 0, sumWB2 = 0;
        for (int i = 0; i < effects.length; i++) {
            finite(effects[i], "Effect at study " + i); positive(standardErrors[i], "SE at study " + i);
            double w = 1.0 / (standardErrors[i] * standardErrors[i]);
            arithmetic(w, "Inverse variance at study " + i);
            if (w <= 0) throw new ArithmeticException("Inverse variance underflow; no study prefix admitted");
            sumW += w; sumW2 += w * w; sumWB += effects[i] * w; sumWB2 += (effects[i] * effects[i]) * w;
        }
        arithmetic(sumW, "Sum of weights"); arithmetic(sumW2, "Sum of squared weights");
        arithmetic(sumWB, "Weighted effects"); arithmetic(sumWB2, "Weighted effect squares");
        double fixedBeta = sumWB / sumW;
        double q = sumWB2 - sumW * (fixedBeta * fixedBeta);
        arithmetic(q, "Cochran Q"); // Preserve a finite negative roundoff Q; do not silently clamp it.
        double tau = 0, fittedW = sumW, fittedWB = sumWB;
        if (model == Model.DERSIMONIAN_LAIRD) {
            double denominator = sumW - sumW2 / sumW;
            if (denominator != 0) tau = (q - (effects.length - 1)) / denominator;
            if (tau < 0) tau = 0;
            arithmetic(tau, "DerSimonian-Laird tau squared");
            fittedW = 0; fittedWB = 0;
            for (int i = 0; i < effects.length; i++) {
                double w = 1.0 / (standardErrors[i] * standardErrors[i] + tau);
                fittedW += w; fittedWB += effects[i] * w;
            }
        }
        arithmetic(fittedW, "Fitted weights"); arithmetic(fittedWB, "Fitted weighted effects");
        if (fittedW <= 0) throw new ArithmeticException("Fitted weights underflow; no result");
        double beta = fittedWB / fittedW, se = 1.0 / Math.sqrt(fittedW), z = beta * Math.sqrt(fittedW);
        arithmetic(beta, "Pooled effect"); arithmetic(se, "Pooled SE"); arithmetic(z, "Pooled z");
        double statistic = z * z;
        if (outputLambda > 1) { double adjusted = beta / (se * Math.sqrt(outputLambda)); statistic = adjusted * adjusted; }
        double p = statistic <= 0 ? 1 : legacyAssociationTail(Math.sqrt(Math.abs(statistic)));
        double qp = q > 0 && effects.length > 1 ? 1.0 - ChiSquare.cumulative(q, effects.length - 1, true, false) : 1.0;
        double h2 = q / (effects.length - 1);
        double i2 = h2 < 1 ? 0 : (h2 - 1) / h2;
        double low = beta - 1.96 * se, high = beta + 1.96 * se;
        double or = Math.exp(beta), lowOr = Math.exp(low), highOr = Math.exp(high);
        double orSe = (or - lowOr) / 1.96;
        return new Result(effects.length, model, beta, se, low, high, z, p, -Math.log10(p), q, qp, i2, tau,
            or, orSe, lowOr, highOr, p == 0, !Double.isFinite(or) || !Double.isFinite(orSe) || !Double.isFinite(lowOr) || !Double.isFinite(highOr));
    }

    private static double legacyAssociationTail(double absoluteZ) {
        if (absoluteZ > 120) return 0;
        double t = 1.0 / (1.0 + 0.33267 * absoluteZ);
        return 2.0 * (0.39894228 * Math.exp(-0.5 * (absoluteZ * absoluteZ)) * t
            * (0.4361836 + t * (0.937298 * t - 0.1201676)));
    }
    private static void finite(double value, String label) {
        if (!Double.isFinite(value)) throw new IllegalArgumentException(label + " must be finite; no study is silently removed");
    }
    private static void positive(double value, String label) {
        finite(value, label);
        if (value <= 0) throw new IllegalArgumentException(label + " must be positive");
    }
    private static void arithmetic(double value, String label) {
        if (!Double.isFinite(value)) throw new ArithmeticException(label + " overflowed; no result admitted");
    }
}
