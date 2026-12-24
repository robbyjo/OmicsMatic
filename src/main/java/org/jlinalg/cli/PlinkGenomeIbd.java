/* SPDX-License-Identifier: GPL-3.0-or-later
 * Finite-sample estimator and normal approximation adapted from PLINK 1.9.0,
 * plink_calc.c and plink_common.c (chrchang/plink-ng 665f8a68ffe9).
 * Copyright (C) 2005-2026 Shaun Purcell, Christopher Chang. */
package org.jlinalg.cli;

/** Unweighted global genome moments, followed by the per-pair triangular solve. */
final class PlinkGenomeIbd {
    enum Mode { BOUNDED, UNBOUNDED, NUDGE }
    record Estimate(double z0, double z1, double z2, double pi) {}
    record Moments(double e00, double e01, double e02, double e11, double e12) {
        Estimate estimate(int n, int ibs0, int ibs1, Mode mode) {
            if (n == 0) return null;
            double z0 = ibs0 / (e00 * n);
            double z1 = (ibs1 - z0 * e01 * n) / (e11 * n);
            double z2 = ((n - ibs0 - ibs1) - n * (z0 * e02 + z1 * e12)) / n;
            if (!Double.isFinite(z0) || !Double.isFinite(z1) || !Double.isFinite(z2))
                return null;
            // Preserve PLINK's order of clipping and conditional rescaling.
            if (mode != Mode.UNBOUNDED) {
                if (z0 > 1) { z0 = 1; z1 = z2 = 0; }
                else if (z1 > 1) { z1 = 1; z0 = z2 = 0; }
                else if (z2 > 1) { z2 = 1; z0 = z1 = 0; }
                else if (z0 < 0) {
                    double scale = 1 / (z1 + z2);
                    z1 *= scale; z2 *= scale; z0 = 0;
                }
                if (z1 < 0) {
                    double scale = 1 / (z0 + z2);
                    z0 *= scale; z2 *= scale; z1 = 0;
                }
                if (z2 < 0) {
                    double scale = 1 / (z0 + z1);
                    z0 *= scale; z1 *= scale; z2 = 0;
                }
            }
            double pi = z1 * 0.5 + z2;
            if (!Double.isFinite(pi)) return null;
            if (mode == Mode.NUDGE && pi * pi < z2) {
                z0 = (1 - pi) * (1 - pi);
                z1 = 2 * pi * (1 - pi);
                z2 = pi * pi;
            }
            return new Estimate(z0, z1, z2, pi);
        }
    }

    private double e00, e01, e02, e11, e12;
    int informative, tooFew, fixed;
    private boolean hasTwoCopiesOfEach;

    /** Contribute one marker from the frequency cohort, independently of any pair's missingness. */
    void add(int copies, int a2Count) {
        if (copies < 4) { tooFew++; return; }
        if (a2Count == 0 || a2Count == copies) { fixed++; return; }
        informative++;
        if (Math.min(a2Count, copies - a2Count) >= 2) hasTwoCopiesOfEach = true;
        double n = copies, p = a2Count / n;
        if (p < 0.5) p = 1 - p;
        double q = 1 - p, p2 = p * p, q2 = q * q;
        double f2 = n * n / ((n - 1) * (n - 2)), f3 = f2 * n / (n - 3);
        double a = p * n, b = q * n, ia = 1 / a, ib = 1 / b;
        double a1 = (a - 1) * ia, a2 = a1 * (a - 2) * ia;
        double b1 = (b - 1) * ib, b2 = b1 * (b - 2) * ib;
        e00 += 2 * p2 * q2 * a1 * b1 * f3;
        e01 += 4 * p * q * f3 * (p2 * a2 + q2 * b2);
        e02 += f3 * (q2 * q2 * b2 * (b - 3) * ib + p2 * p2 * a2 * (a - 3) * ia
                + 4 * p2 * q2 * a1 * b1);
        e11 += 2 * p * q * f2 * (p * a1 + q * b1);
        e12 += f2 * (p2 * p * a2 + q2 * q * b2 + p2 * q * a1 + p * q2 * b1);
    }

    Moments mean() throws VariantScoreAnalysis.Unavailable {
        // Singletons alone cannot identify Z0, even when finite precision gives a tiny positive e00.
        if (!hasTwoCopiesOfEach || !(e00 > 0 && e11 > 0))
            throw new VariantScoreAnalysis.Unavailable("No identifiable IBD model. Check frequency samples "
                    + "and autosomal markers. At least one site must have two copies of each allele");
        double factor = 1.0 / informative;
        return new Moments(e00 * factor, e01 * factor, e02 * factor, e11 * factor, e12 * factor);
    }

    /** PLINK uses a specific polynomial approximation and rounded null proportions. */
    static double ppc(int hom, int het) {
        if (hom + het == 0) return Double.NaN;
        double inv = 1.0 / (hom + het);
        double z = (het * inv - 0.666666) / Math.sqrt(0.2222222 * inv);
        double t = 1 / (1 + 0.2316419 * Math.abs(z));
        double tail = Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI) * t
                * (0.31938153 + t * (-0.356563782 + t * (1.781477937
                + t * (-1.821255978 + 1.330274429 * t))));
        return z >= 0 ? 1 - tail : tail;
    }
}
