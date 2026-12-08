/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import com.google.gson.*;

/** Scalar-seeded or restored NumPy legacy RandomState with its cached polar Gaussian. */
final class SpageRandomState {
    private static final int LENGTH = 624;
    private final int[] state;
    private int at;
    private boolean hasGaussian;
    private double cached;

    SpageRandomState(long seed) {
        if (seed < 0 || seed > 0xffffffffL) throw new IllegalArgumentException("Expected a uint32 NumPy seed");
        state = new int[LENGTH];
        state[0] = (int)seed;
        for (int i = 1; i < LENGTH; i++) state[i] = 1812433253 * (state[i-1] ^ (state[i-1] >>> 30)) + i;
        at = LENGTH;
    }

    private SpageRandomState(int[] state, int at, boolean hasGaussian, double cached) {
        this.state = state; this.at = at; this.hasGaussian = hasGaussian; this.cached = cached;
    }

    static SpageRandomState read(Path file) throws IOException {
        try (var reader = FollowupSupport.textReader(file)) {
            var obj = JsonParser.parseReader(reader).getAsJsonObject();
            if (!"MT19937".equals(obj.get("bit_generator").getAsString())) throw new IllegalArgumentException();
            var keys = obj.getAsJsonArray("keys");
            if (keys.size() != LENGTH) throw new IllegalArgumentException();
            int[] state = new int[LENGTH];
            boolean any = false;
            for (int i = 0; i < LENGTH; i++) {
                long key = keys.get(i).getAsBigDecimal().longValueExact();
                if (key < 0 || key > 0xffffffffL) throw new IllegalArgumentException();
                state[i] = (int)key;
                any |= key != 0;
            }
            int pos = obj.get("pos").getAsBigDecimal().intValueExact();
            int flag = obj.get("has_gauss").getAsBigDecimal().intValueExact();
            double gaussian = obj.get("cached_gaussian").getAsDouble();
            if (!any || pos < 0 || pos > LENGTH || flag < 0 || flag > 1 || !Double.isFinite(gaussian))
                throw new IllegalArgumentException();
            return new SpageRandomState(state, pos, flag == 1, gaussian);
        } catch (RuntimeException ex) {
            throw new IOException("Invalid NumPy RandomState JSON. Supply bit_generator MT19937, 624 uint32 keys, pos, has_gauss and cached_gaussian", ex);
        }
    }

    SpageRandomState copy() {return new SpageRandomState(state.clone(), at, hasGaussian, cached);}

    private int nextInt() {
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

    /** NumPy RandomState.randint(upper), using masked interval sampling. */
    int below(int upper) {
        if (upper < 1) throw new IllegalArgumentException("Empty random index range");
        if (upper == 1) return 0;
        int mask = -1 >>> Integer.numberOfLeadingZeros(upper-1), value;
        do {value = nextInt() & mask;} while (value >= upper);
        return value;
    }

    double uniform() {
        long a = nextInt() >>> 5, b = nextInt() >>> 6;
        return (a * 67108864.0 + b) / 9007199254740992.0;
    }

    double normal() {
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
