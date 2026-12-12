/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import org.jlinalg.stats.NumpyRandomState;
import java.nio.file.Path;
import com.google.gson.*;

/** Scalar-seeded or restored NumPy legacy RandomState with its cached polar Gaussian. */
final class SpageRandomState extends NumpyRandomState {
    SpageRandomState(long seed) { super(seed); }

    private SpageRandomState(int[] state, int at, boolean hasGaussian, double cached) {
        super(state, at, hasGaussian, cached);
    }

    private SpageRandomState(SpageRandomState source) { super(source); }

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

    SpageRandomState copy() { return new SpageRandomState(this); }

    /** NumPy RandomState.randint(upper), using masked interval sampling. */
    int below(int upper) {
        if (upper < 1) throw new IllegalArgumentException("Empty random index range");
        if (upper == 1) return 0;
        int mask = -1 >>> Integer.numberOfLeadingZeros(upper-1), value;
        do {value = nextInt() & mask;} while (value >= upper);
        return value;
    }
}
