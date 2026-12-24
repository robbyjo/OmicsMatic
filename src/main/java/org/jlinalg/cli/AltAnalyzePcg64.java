/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.stats.NumpyPcg64;

/** Retain the existing CLI interfaces to NumPy's root stream. */
final class AltAnalyzePcg64 {
    private final NumpyPcg64 random;
    AltAnalyzePcg64(int seed) { random = new NumpyPcg64(seed); }
    long raw() { return random.raw(); }
    int index(int size) { return random.index(size); }
    float offset(double jitter) { return random.offset(jitter); }
}
