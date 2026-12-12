/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

/** Scalar-seeded NumPy legacy MT19937 with 53-bit uniforms and cached polar Gaussians. */
public class NumpyRandomState {
    protected static final int LENGTH = 624;
    private final int[] state;
    private int at;
    private boolean hasGaussian;
    private double cached;

    public NumpyRandomState(long seed) {
        if (seed < 0 || seed > 0xffffffffL) throw new IllegalArgumentException("Expected a uint32 NumPy seed");
        state = new int[LENGTH];
        state[0] = (int)seed;
        for (int i = 1; i < LENGTH; i++) state[i] = 1812433253 * (state[i-1] ^ (state[i-1] >>> 30)) + i;
        at = LENGTH;
    }

    protected NumpyRandomState(int[] state, int at, boolean hasGaussian, double cached) {
        this.state = state; this.at = at; this.hasGaussian = hasGaussian; this.cached = cached;
    }

    protected NumpyRandomState(NumpyRandomState source) {
        this(source.state.clone(), source.at, source.hasGaussian, source.cached);
    }

    /** Next MT19937 output word; unsigned bits are preserved in the returned int. */
    public int nextInt() {
        if (at == LENGTH) {
            for (int k = 0; k < LENGTH; k++) {
                int y = (state[k] & 0x80000000) | (state[(k+1)%LENGTH] & 0x7fffffff);
                state[k] = state[(k+397)%LENGTH] ^ (y >>> 1) ^ ((y & 1) == 0 ? 0 : 0x9908b0df);
            }
            at = 0;
        }
        int y = state[at++];
        y ^= y >>> 11;
        y ^= (y << 7) & 0x9d2c5680;
        y ^= (y << 15) & 0xefc60000;
        return y ^ (y >>> 18);
    }

    public double uniform() {
        long a = nextInt() >>> 5, b = nextInt() >>> 6;
        return (a * 67108864.0 + b) / 9007199254740992.0;
    }

    public double normal() {
        if (hasGaussian) {hasGaussian = false; return cached;}
        double x, y, radius;
        do {
            x = 2*uniform()-1; y = 2*uniform()-1; radius = x*x + y*y;
        } while (radius >= 1 || radius == 0);
        double factor = Math.sqrt(-2*Math.log(radius)/radius);
        cached = factor*x;
        hasGaussian = true;
        return factor*y;
    }
}
