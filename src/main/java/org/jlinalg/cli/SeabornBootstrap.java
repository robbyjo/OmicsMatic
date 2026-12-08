/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** NumPy SeedSequence/PCG64 bounded draws for reproducible seaborn paired-row bootstrap samples. */
final class SeabornBootstrap {
    private static final long MULT_HIGH = 2549297995355413924L;
    private static final long MULT_LOW = 4865540595714422341L;
    private long high, low, incHigh, incLow;
    private boolean hasCached;
    private int cached;
    private int hashMultiplier = 0x43b0d7e5;

    SeabornBootstrap(long seed) {
        if (seed < 0) throw new IllegalArgumentException("Require a nonnegative seed");
        int[] pool = {mixSeed((int)seed), mixSeed((int)(seed >>> 32)), mixSeed(0), mixSeed(0)};
        for (int from = 0; from < pool.length; from++) for (int to = 0; to < pool.length; to++) {
            if (from != to) {
                int mix = 0xca01f9dd * pool[to] - 0x4973f715 * mixSeed(pool[from]);
                pool[to] = mix ^ (mix >>> 16);
            }
        }
        long[] words = new long[4];
        int multiplier = 0x8b51f9dd;
        for (int i = 0; i < 8; i++) {
            int v = pool[i % 4] ^ multiplier;
            multiplier *= 0x58f38ded;
            v *= multiplier;
            words[i / 2] |= Integer.toUnsignedLong(v ^ (v >>> 16)) << (32 * (i % 2));
        }
        incHigh = (words[2] << 1) | (words[3] >>> 63);
        incLow = (words[3] << 1) | 1;
        step();
        long sum = low + words[1];
        high += words[0] + (Long.compareUnsigned(sum, low) < 0 ? 1 : 0);
        low = sum;
        step();
    }
    private int mixSeed(int v) {
        v ^= hashMultiplier;
        hashMultiplier *= 0x931e8875;
        v *= hashMultiplier;
        return v ^ (v >>> 16);
    }
    private void step() {
        long productLow = low * MULT_LOW;
        long sum = productLow + incLow;
        high = high * MULT_LOW + low * MULT_HIGH + Math.multiplyHigh(low, MULT_LOW) + ((low >> 63) & MULT_LOW) + incHigh
                + (Long.compareUnsigned(sum, productLow) < 0 ? 1 : 0);
        low = sum;
    }
    private int next32() {
        if (hasCached) { hasCached = false; return cached; }
        step();
        long bits = Long.rotateRight(high ^ low, (int)(high >>> 58));
        cached = (int)(bits >>> 32);
        hasCached = true;
        return (int)bits;
    }
    int index(int size) {
        if (size <= 0) throw new IllegalArgumentException("Require a positive sample size");
        if (size == 1) return 0;
        long threshold = 0x100000000L % size;
        long product;
        do { product = Integer.toUnsignedLong(next32()) * size; }
        while ((product & 0xffffffffL) < threshold);
        return (int)(product >>> 32);
    }
}
