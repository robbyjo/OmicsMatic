/* SPDX-License-Identifier: GPL-3.0-or-later
 *
 * Integer specialization of the SunPro lgamma algorithm in glibc 2.39
 * https://github.com/bminor/glibc/blob/glibc-2.39/sysdeps/ieee754/dbl-64/e_lgamma_r.c
 * Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
 * Developed at SunPro, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this software is freely
 * granted, provided that this notice is preserved.
 */
package org.jlinalg.cli;

import org.apache.commons.math3.util.FastMath;

/**
 * Integer log-binomial evaluated in the order used by ANGSD's fet.c.
 * All (depth, errors) pairs through depth 200 match the glibc 2.39 x86-64
 * oracle bit for bit. Above this range the Java logarithm can round differently.
 */
final class AngsdLogBinomial {
    static final int VERIFIED_DEFAULT_DEPTH = 200;
    private static final int[] SMALL_FACTORIALS = {1, 1, 2, 6, 24, 120, 720};
    private static final double[] STIRLING = {
        0.418938533204672725052, 0.0833333333333329678849, -0.00277777777728775536470,
        0.000793650558643019558500, -0.000595187557450339963135,
        0.000836339918996282139126, -0.00163092934096575273989
    };

    private AngsdLogBinomial() {}

    static double logChoose(int depth, int errors) {
        if (errors == 0 || errors == depth) return 0;
        return logFactorial(depth) - logFactorial(errors) - logFactorial(depth - errors);
    }

    private static double logFactorial(int n) {
        if (n < SMALL_FACTORIALS.length) return FastMath.log(SMALL_FACTORIALS[n]);
        double x = n + 1.0;
        double inverse = 1.0 / x;
        double squared = inverse * inverse;
        double polynomial = STIRLING[STIRLING.length - 1];
        for (int i = STIRLING.length - 2; i >= 1; i--) {
            polynomial = STIRLING[i] + squared * polynomial;
        }
        double correction = STIRLING[0] + inverse * polynomial;
        return (x - 0.5) * (FastMath.log(x) - 1.0) + correction;
    }
}
