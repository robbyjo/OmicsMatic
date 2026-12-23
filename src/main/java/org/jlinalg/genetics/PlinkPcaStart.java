/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later
 * SFMT attribution and BSD-3-Clause terms appear below. */
package org.jlinalg.genetics;

/**
 * Single-seed, single-thread PLINK 2 approximate PCA start.
 * The stream starts before any random thinning or other random operations.
 * See PLINK-NG commit 1efd90f09cf43c6ec6eb44bb76a11963c7c5d69d,
 * 2.0/include/SFMT.{c,h} and 2.0/plink2_random.{cc,h}.
 */
final class PlinkPcaStart {
    private static final int WORDS = 156 * 4;
    private static final int[] MASK = {0xdfffffef, 0xddfecb7f, 0xbffaffff, 0xbffffff6};

    private final int[] state = new int[WORDS];
    private int next = WORDS;

    private PlinkPcaStart(int seed) {
        // Single unsigned 32-bit seed. Java int overflow supplies arithmetic modulo 2^32.
        state[0] = seed;
        for (int i = 1; i < WORDS; i++) {
            int x = state[i - 1];
            state[i] = 1812433253 * (x ^ (x >>> 30)) + i;
        }
        // SFMT19937 period certification. Only the first and fourth masks are nonzero.
        int parity = (state[0] & 1) ^ (state[3] & 0x13c9e684);
        if ((Integer.bitCount(parity) & 1) == 0) state[0] ^= 1;
    }

    /** Rows are fitted samples in input order, with two consecutive columns per requested PC. */
    static double[][] gaussian(int samples, int width, int seed) {
        if (samples < 1 || width < 2 || (width & 1) != 0)
            throw new IllegalArgumentException("PCA start requires samples and a positive even width");
        PlinkPcaStart stream = new PlinkPcaStart(seed);
        double[][] g = new double[samples][width];
        for (double[] row : g) {
            for (int j = 0; j < width; j += 2) {
                double radius = StrictMath.sqrt(-2.0 * StrictMath.log(stream.uniform()));
                double angle = (2.0 * Math.PI) * stream.uniform();
                row[j] = radius * StrictMath.sin(angle);
                row[j + 1] = radius * StrictMath.cos(angle);
            }
        }
        return g;
    }

    private double uniform() {
        if (next == WORDS) refill();
        return (Integer.toUnsignedLong(state[next++]) + 0.5) * 0x1.0p-32;
    }

    private void refill() {
        // Each four-word block is one little-endian 128-bit integer. Only the
        // two byte shifts cross lane boundaries. Descending order preserves
        // the input low words needed for the left shift during in-place updates.
        int c = WORDS - 8;
        int d = WORDS - 4;
        for (int a = 0; a < WORDS; a += 4) {
            int b = (a + 122 * 4) % WORDS;
            for (int j = 3; j >= 0; j--) {
                int left = (state[a + j] << 8) | (j == 0 ? 0 : state[a + j - 1] >>> 24);
                int right = (state[c + j] >>> 8) | (j == 3 ? 0 : state[c + j + 1] << 24);
                state[a + j] ^= left ^ right ^ ((state[b + j] >>> 11) & MASK[j]) ^ (state[d + j] << 18);
            }
            c = d;
            d = a;
        }
        next = 0;
    }

    // Retain the notice with both the source and the compiled class.
    static final String SFMT_NOTICE = """
            Copyright (C) 2006, 2007 Mutsuo Saito, Makoto Matsumoto and Hiroshima
            University.
            Copyright (C) 2012 Mutsuo Saito, Makoto Matsumoto, Hiroshima
            University and The University of Tokyo.
            All rights reserved.

            The 3-clause BSD License is applied to this software:

            Redistribution and use in source and binary forms, with or without
            modification, are permitted provided that the following conditions are met:

            - Redistributions of source code must retain the above copyright notice,
              this list of conditions and the following disclaimer.
            - Redistributions in binary form must reproduce the above copyright notice,
              this list of conditions and the following disclaimer in the documentation
              and/or other materials provided with the distribution.
            - Neither the names of Hiroshima University, The University of Tokyo nor the
              names of its contributors may be used to endorse or promote products
              derived from this software without specific prior written permission.

            THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
            AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
            IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
            ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
            LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
            CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
            SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
            INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
            CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
            ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
            POSSIBILITY OF SUCH DAMAGE.
            """;
}
