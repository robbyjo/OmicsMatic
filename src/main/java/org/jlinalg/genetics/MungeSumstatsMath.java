/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.Objects;
import jdistlib.ChiSquare;

/**
 * Numerical operations used by unchanged MungeSumstats 1.10.1.
 *
 * <p>This class does not infer column meanings, reference alleles or genome
 * builds. Callers must supply the complete declared population. It refuses
 * nonfinite results, including the source's R integer overflow and zero-P
 * infinite Z, rather than substituting a finite statistic. It is a numerical
 * component, not a replacement for the package's reference-dependent QC.</p>
 */
public final class MungeSumstatsMath {
    private MungeSumstatsMath() { }

    /** Source formulas have deliberately different factors of two. */
    public enum SampleSize { SUM, GIANT, METAL, LDSC }

    /**
     * Reproduce {@code compute_sample_size_neff}, including R's truncation
     * toward zero. LDSC uses the mean case proportion among ALL rows tied
     * for the largest total sample size, not each row's own proportion.
     * No existing output column, missing-value policy or header is inferred.
     */
    public static int[] sampleSizes(double[] cases, double[] controls,
                                    SampleSize method) {
        Objects.requireNonNull(cases, "cases");
        Objects.requireNonNull(controls, "controls");
        Objects.requireNonNull(method, "method");
        if (cases.length == 0 || cases.length != controls.length)
            throw new IllegalArgumentException("Complete aligned nonempty case/control columns required");
        double[] total = new double[cases.length];
        double maximum = 0;
        for (int i = 0; i < total.length; i++) {
            nonnegative(cases[i], "case count");
            nonnegative(controls[i], "control count");
            total[i] = finite(cases[i] + controls[i], "total sample size");
            maximum = Math.max(maximum, total[i]);
        }
        double normalizer = 1;
        if (method == SampleSize.LDSC) {
            double[] tied = new double[total.length];
            int n = 0;
            for (int i = 0; i < total.length; i++)
                if (total[i] == maximum) tied[n++] = cases[i] / total[i];
            normalizer = MungeSumstatsMean.fractions(tied, n);
            positive(normalizer, "complete tied-maximum LDSC proportion");
        }
        int[] out = new int[total.length];
        for (int i = 0; i < out.length; i++) {
            double n = switch (method) {
                case SUM -> total[i];
                case GIANT -> 2.0 / (1.0 / cases[i] + 1.0 / controls[i]);
                case METAL -> 4.0 / (1.0 / cases[i] + 1.0 / controls[i]);
                case LDSC -> total[i] * (cases[i] / total[i]) / normalizer;
            };
            finite(n, "original sample-size result");
            // INT_MIN is R's NA_INTEGER; positive truncations > INT_MAX
            // become NA with an original R warning, not a saturated integer.
            if (n < 0 || n >= 2147483648.0)
                throw new ArithmeticException("Original R integer sample size unavailable; no saturation or missing-value repair");
            out[i] = (int) n;
        }
        return out;
    }

    /** Original check_zscore's BETA / SE expression; SE must be positive. */
    public static double zFromBeta(double beta, double standardError) {
        finite(beta, "BETA");
        positive(standardError, "SE");
        return finite(beta / standardError, "BETA/SE Z");
    }

    /**
     * Original check_zscore's sign(BETA)*sqrt(qchisq(P,1,lower=FALSE)).
     * This does not establish that P and BETA describe the same model.
     * In particular P=0 is refused, not censored or replaced by an epsilon.
     */
    public static double zFromP(double beta, double p) {
        finite(beta, "BETA");
        finite(p, "P");
        if (p < 0 || p > 1) throw new IllegalArgumentException("P must be in [0,1]");
        return finite(Math.signum(beta) * Math.sqrt(ChiSquare.quantile(p, 1, false, false)),
                      "original signed inverse-chi-square Z");
    }

    /** Columns transformed by the original check_allele_flip operation. */
    public enum Effect { BETA, OR, LOG_ODDS, SIGNED_SUMSTAT, Z, FRQ }

    /**
     * Apply one explicitly requested original allele swap. Reference matching,
     * biallelic admissibility and whether Z/FRQ should flip remain caller choices.
     * There is no complement, strand inference or MAF/effect-frequency inference.
     */
    public static double flippedEffect(double value, Effect column) {
        finite(value, "effect value");
        Objects.requireNonNull(column, "column");
        return finite(switch (column) {
            case FRQ -> 1.0 - value;
            case OR -> 1.0 / value;
            default -> value * -1.0;
        }, "original flipped effect");
    }

    private static void positive(double x, String field) {
        finite(x, field);
        if (!(x > 0)) throw new IllegalArgumentException("Positive " + field + " required");
    }

    private static void nonnegative(double x, String field) {
        finite(x, field);
        if (x < 0) throw new IllegalArgumentException("Nonnegative " + field + " required");
    }

    private static double finite(double x, String field) {
        if (!Double.isFinite(x)) throw new ArithmeticException("Nonfinite " + field + "; no complete numerical result");
        return x;
    }
}
