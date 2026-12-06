/*
 * Copyright (C) 2023 Intel Corporation. SPDX-License-Identifier: BSD-3-Clause.
 * Java adaptation of NumPy 1.26.4's SVML __svml_log28 and __svml_log2f16 at 1b21e453.
 * The upstream license and source location are in META-INF/licenses/gtex-numpy-svml.txt.
 */
package org.jlinalg.cli;

/** Reproduces NumPy's AVX512_SKX binary64 and binary32 log2 rounding on a portable JVM. */
final class GtexNumpyLog2 {
    private GtexNumpyLog2() {}

    // First normalized mantissa (upper 16 fraction bits) at which the rounded
    // VRCP14 estimate drops one 1/32 step. The 16 transitions cover [1,2).
    private static final int[] BIN_START = {
        0x040f, 0x0c97, 0x15b4, 0x1f70, 0x29e6, 0x3523, 0x4143, 0x4e5f,
        0x5c99, 0x6c15, 0x7d07, 0x8f9c, 0xa41a, 0xbad0, 0xd41c, 0xf080
    };
    // Negative log2 of the rounded reciprocal after the exponent adjustment.
    private static final double[] TABLE = {
        0x0.0p+0, -0x1.663f6fac91316p-4, -0x1.5c01a39fbd688p-3, -0x1.fbc16b902680ap-3,
        -0x1.49a784bcd1b8bp-2, -0x1.91bba891f1709p-2, -0x1.d6753e032ea0fp-2, -0x1.0c10500d63aa6p-1,
        0x1.a8ff971810a5ep-2, 0x1.6cb0f6865c8eap-2, 0x1.32bfee370ee68p-2, 0x1.f5fd8a9063e35p-3,
        0x1.8a8980abfbd32p-3, 0x1.22dadc2ab3497p-3, 0x1.7d60496cfbb4cp-4, 0x1.77394c9d958d5p-5
    };

    static double value(double x) {
        if (!(x > 0) || !Double.isFinite(x)) return Math.log(x);
        int exponent = Math.getExponent(x);
        if (exponent == Double.MIN_EXPONENT - 1) {
            x = Math.scalb(x, 54);
            exponent = Math.getExponent(x) - 54;
        }
        long fraction = Double.doubleToRawLongBits(x) & 0x000fffffffffffffL;
        double mantissa = Double.longBitsToDouble(fraction | 0x3ff0000000000000L);
        int prefix = (int) (fraction >>> 36);
        int low = 0, high = BIN_START.length;
        while (low < high) {
            int middle = (low + high) >>> 1;
            if (prefix < BIN_START[middle]) high = middle;
            else low = middle + 1;
        }
        int bin = 32 - low;
        if (bin < 24) exponent++;
        double reduced = Math.fma(mantissa, bin * 0x1p-5, -1.0);
        double squared = reduced * reduced;
        double fourth = squared * squared;
        double p0 = Math.fma(reduced, 0x1.4904bda0e1d12p-3, -0x1.71fb84deb5ccep-3);
        double p1 = Math.fma(reduced, 0x1.a617351818613p-3, -0x1.ec707e4e3144cp-3);
        double p2 = Math.fma(reduced, 0x1.2776c5114d91ap-2, -0x1.71547653d0f8dp-2);
        double p3 = Math.fma(reduced, 0x1.ec709dc3a029fp-2, -0x1.71547652b82d4p-1);
        double upper = Math.fma(p0, squared, p1);
        double lower = Math.fma(p2, squared, p3);
        double polynomial = Math.fma(upper, fourth, lower);
        polynomial = Math.fma(polynomial, reduced, 0x1.71547652b82fep+0);
        return exponent + Math.fma(reduced, polynomial, TABLE[bin & 15]);
    }

    private static final float[][] FLOAT_COEFFICIENTS = {
        {
            -0x1.4efc94p-2f, -0x1.155c7ap-2f, -0x1.cffc64p-3f, -0x1.87a36cp-3f,
            -0x1.4d4b12p-3f, -0x1.1dc136p-3f, -0x1.ed5142p-4f, -0x1.ac7692p-4f,
            -0x1.b09ca2p-1f, -0x1.7d0142p-1f, -0x1.5125e0p-1f, -0x1.2ba6eep-1f,
            -0x1.0b6a4ap-1f, -0x1.df1c60p-2f, -0x1.aeb91ep-2f, -0x1.848308p-2f
        },
        {
            0x1.eb2218p-2f, 0x1.e08b42p-2f, 0x1.cfb0fcp-2f, 0x1.bb7708p-2f,
            0x1.a5adbep-2f, 0x1.8f77a4p-2f, 0x1.79885ep-2f, 0x1.644c2cp-2f,
            0x1.1e6732p-2f, 0x1.62447cp-2f, 0x1.93b694p-2f, 0x1.b6f412p-2f,
            0x1.cf3434p-2f, 0x1.deef96p-2f, 0x1.e80f48p-2f, 0x1.ec0f68p-2f
        },
        {
            -0x1.715268p-1f, -0x1.70fbccp-1f, -0x1.6fede0p-1f, -0x1.6e0916p-1f,
            -0x1.6b5114p-1f, -0x1.67da08p-1f, -0x1.63beacp-1f, -0x1.5f1b04p-1f,
            -0x1.82d028p-1f, -0x1.7b5eb0p-1f, -0x1.76b810p-1f, -0x1.73f454p-1f,
            -0x1.726e26p-1f, -0x1.71afc2p-1f, -0x1.71659ap-1f, -0x1.7154c4p-1f
        },
        {
            0x1.715476p+0f, 0x1.715380p+0f, 0x1.714dd0p+0f, 0x1.713e9cp+0f,
            0x1.712196p+0f, 0x1.70f362p+0f, 0x1.70b1b0p+0f, 0x1.705b20p+0f,
            0x1.70cabcp+0f, 0x1.711074p+0f, 0x1.7135d4p+0f, 0x1.71485ep+0f,
            0x1.715090p+0f, 0x1.715392p+0f, 0x1.71545ep+0f, 0x1.715476p+0f
        }
    };

    // The NumPy binary32 kernel interpolates over 16 intervals of the
    // mantissa in [0.75,1.5). Each polynomial step rounds once to binary32.
    static float value(float x) {
        if (!(x > 0) || !Float.isFinite(x)) return (float) Math.log(x);
        int exponent = Math.getExponent(x);
        if (exponent == Float.MIN_EXPONENT - 1) {
            x = Math.scalb(x, 24);
            exponent = Math.getExponent(x) - 24;
        }
        int fraction = Float.floatToRawIntBits(x) & 0x007fffff;
        float mantissa = Float.intBitsToFloat(0x3f800000 | fraction);
        if (mantissa >= 1.5f) {
            mantissa *= 0.5f;
            exponent++;
        }
        int interval = (Float.floatToRawIntBits(mantissa) >>> 19) & 15;
        float reduced = mantissa - 1.0f;
        float polynomial = FLOAT_COEFFICIENTS[0][interval];
        for (int i = 1; i < FLOAT_COEFFICIENTS.length; i++) {
            polynomial = Math.fma(polynomial, reduced, FLOAT_COEFFICIENTS[i][interval]);
        }
        return Math.fma(polynomial, reduced, (float) exponent);
    }
}
