/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.math.BigInteger;

/** R4.3.3 real_mean on the qualified x86_64,64-significand-bit profile. */
final class MungeSumstatsMean {
    private MungeSumstatsMean() { }

    static double fractions(double[] values, int n) {
        if (n < 1 || n > values.length) throw new IllegalArgumentException("Complete nonempty mean population required");
        boolean constant = true;
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(values[i]) || values[i] < 0 || values[i] > 1)
                throw new ArithmeticException("Unavailable original case proportion");
            constant &= values[i] == values[0];
        }
        // With at most Integer.MAX_VALUE identical binary64 fractions, R's
        // corrected wide mean rounds back to that same binary64 operand.
        if (constant) return values[0];
        Wide sum = Wide.ZERO;
        for (int i = 0; i < n; i++) sum = sum.add(Wide.of(values[i]));
        Wide mean = sum.divide(n), correction = Wide.ZERO;
        for (int i = 0; i < n; i++) correction = correction.add(Wide.of(values[i]).subtract(mean));
        return mean.add(correction.divide(n)).toDouble();
    }

    /**
     * Exact dyadic operands with rounding to64 significand bits after EACH
     * wide operation, followed by R's final binary64 conversion. Fractions and
     * their bounded sums cannot overflow/underflow the qualified wide format.
     * This emulates the original operations, rather than choosing a decimal
     * precision or rounding the sum to binary64 before dividing by n.
     */
    private record Wide(BigInteger significand, int exponent) {
        static final Wide ZERO = new Wide(BigInteger.ZERO, 0);
        static Wide of(double value) {
            if (value == 0) return ZERO;
            long bits = Double.doubleToRawLongBits(value);
            int e = (int) ((bits >>> 52) & 0x7ff);
            long fraction = bits & 0x000fffffffffffffL;
            BigInteger m = BigInteger.valueOf(e == 0 ? fraction : fraction | (1L << 52));
            return new Wide(bits < 0 ? m.negate() : m, e == 0 ? -1074 : e - 1075);
        }
        static BigInteger roundedRight(BigInteger positive, int shift) {
            if (shift <= 0) return positive.shiftLeft(-shift);
            BigInteger q = positive.shiftRight(shift);
            if (positive.testBit(shift - 1) && (positive.getLowestSetBit() < shift - 1 || q.testBit(0)))
                q = q.add(BigInteger.ONE);
            return q;
        }
        static Wide round(BigInteger signed, int exponent, int precision) {
            if (signed.signum() == 0) return ZERO;
            int shift = Math.max(0, signed.abs().bitLength() - precision);
            BigInteger q = roundedRight(signed.abs(), shift);
            exponent += shift;
            if (q.bitLength() > precision) { q = q.shiftRight(1); exponent++; }
            return new Wide(signed.signum() < 0 ? q.negate() : q, exponent);
        }
        Wide add(Wide other) {
            if (significand.signum() == 0) return other;
            if (other.significand.signum() == 0) return this;
            int shared = Math.min(exponent, other.exponent);
            return round(significand.shiftLeft(exponent - shared)
                    .add(other.significand.shiftLeft(other.exponent - shared)), shared, 64);
        }
        Wide subtract(Wide other) { return add(new Wide(other.significand.negate(), other.exponent)); }
        Wide divide(int n) {
            if (n < 1) throw new IllegalArgumentException("Positive exact divisor required");
            if (significand.signum() == 0) return ZERO;
            BigInteger numerator = significand.abs(), denominator = BigInteger.valueOf(n);
            int k = numerator.bitLength() - denominator.bitLength();
            boolean below = k >= 0 ? numerator.compareTo(denominator.shiftLeft(k)) < 0
                    : numerator.shiftLeft(-k).compareTo(denominator) < 0;
            if (below) k--;
            int shift = 63 - k;
            if (shift >= 0) numerator = numerator.shiftLeft(shift);
            else denominator = denominator.shiftLeft(-shift);
            BigInteger[] qr = numerator.divideAndRemainder(denominator);
            int halfway = qr[1].shiftLeft(1).compareTo(denominator);
            if (halfway > 0 || halfway == 0 && qr[0].testBit(0)) qr[0] = qr[0].add(BigInteger.ONE);
            return round(significand.signum() < 0 ? qr[0].negate() : qr[0], exponent - shift, 64);
        }
        double toDouble() {
            if (significand.signum() == 0) return 0;
            int top = significand.abs().bitLength() - 1 + exponent;
            if (top >= -1022) {
                Wide rounded = round(significand, exponent, 53);
                return Math.scalb(rounded.significand.doubleValue(), rounded.exponent);
            }
            BigInteger mantissa = roundedRight(significand.abs(), -1074 - exponent);
            long sign = significand.signum() < 0 ? Long.MIN_VALUE : 0;
            return Double.longBitsToDouble(sign | mantissa.longValueExact());
        }
    }
}
