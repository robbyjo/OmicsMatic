/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** NumPy floating reductions used by SciPy compressed matrices. */
final class NumpyReduction {
    private NumpyReduction() {}

    static double reduceAt(double[] values, int length, boolean float32) {
        return length == 0 ? 0 : add(values[0], pairwise(values, 1, length - 1, float32), float32);
    }

    private static double add(double x, double y, boolean float32) {
        return float32 ? (float)(x + y) : x + y;
    }

    static double pairwise(double[] x, int start, int length, boolean float32) {
        if (length < 8) {
            double sum = -0.0;
            for (int i = start; i < start + length; i++) sum = add(sum, x[i], float32);
            return sum;
        }
        if (length > 128) {
            int half = (length / 2) & ~7;
            return add(pairwise(x, start, half, float32), pairwise(x, start + half, length - half, float32), float32);
        }
        double[] lanes = Arrays.copyOfRange(x, start, start + 8);
        int full = length & ~7;
        for (int i = 8; i < full; i += 8) for (int j = 0; j < 8; j++)
            lanes[j] = add(lanes[j], x[start + i + j], float32);
        double left = add(add(lanes[0], lanes[1], float32), add(lanes[2], lanes[3], float32), float32);
        double right = add(add(lanes[4], lanes[5], float32), add(lanes[6], lanes[7], float32), float32);
        double sum = add(left, right, float32);
        for (int i = full; i < length; i++) sum = add(sum, x[start + i], float32);
        return sum;
    }

}
