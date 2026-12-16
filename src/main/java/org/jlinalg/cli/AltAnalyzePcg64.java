/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** NumPy SeedSequence for a single nonnegative int and PCG64 XSL-RR, as used by default_rng. */
final class AltAnalyzePcg64 {
    private static final long MULT_HI = 2549297995355413924L, MULT_LO = 4865540595714422341L;
    private final long incHi, incLo;
    private long high, low, spare = -1;

    AltAnalyzePcg64(int seed) {
        if (seed < 0) throw new IllegalArgumentException("Use a nonnegative seed");
        long[] words = expand(seed);
        incHi = (words[2] << 1) | (words[3] >>> 63);
        incLo = (words[3] << 1) | 1;
        low = incLo + words[1];
        high = incHi + words[0] + carry(low, incLo);
        step();
    }

    private static int fold(int x) { return x ^ (x >>> 16); }
    private static long carry(long sum, long addend) { return Long.compareUnsigned(sum, addend) < 0 ? 1 : 0; }

    private static long[] expand(int seed) {
        int[] pool = {seed, 0, 0, 0};
        int key = 0x43b0d7e5;
        for (int i = 0; i < 4; i++) {
            int v = pool[i] ^ key;
            key *= 0x931e8875;
            pool[i] = fold(v * key);
        }
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                if (i == j) continue;
                int v = pool[i] ^ key;
                key *= 0x931e8875;
                pool[j] = fold(pool[j] * 0xca01f9dd - fold(v * key) * 0x4973f715);
            }
        }
        key = 0x8b51f9dd;
        long[] words = new long[4];
        for (int i = 0; i < 8; i++) {
            int v = pool[i % 4] ^ key;
            key *= 0x58f38ded;
            words[i / 2] |= Integer.toUnsignedLong(fold(v * key)) << (32 * (i % 2));
        }
        return words;
    }

    private void step() {
        long product = low * MULT_LO;
        // Unsigned high product, with the known positive low multiplier.
        high = high * MULT_LO + low * MULT_HI + Math.multiplyHigh(low, MULT_LO)
                + (low < 0 ? MULT_LO : 0) + incHi + carry(product + incLo, product);
        low = product + incLo;
    }

    long raw() {
        step();
        return Long.rotateRight(high ^ low, (int) (high >>> 58));
    }

    private long half() {
        if (spare >= 0) {
            long value = spare;
            spare = -1;
            return value;
        }
        long value = raw();
        spare = value >>> 32;
        return value & 0xffffffffL;
    }

    int index(int size) {
        if (size < 1) throw new IllegalArgumentException("Cannot sample an empty group");
        if (size == 1) return 0;
        long product;
        do {
            product = half() * size;
        } while ((product & 0xffffffffL) < (1L << 32) % size);
        return (int) (product >>> 32);
    }

    float offset(double jitter) {
        if (jitter == 0) return 0;
        return (float) ((raw() >>> 11) * 0x1.0p-53 * (2 * jitter) - jitter);
    }
}
