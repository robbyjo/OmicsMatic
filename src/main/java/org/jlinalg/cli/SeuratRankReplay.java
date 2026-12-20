/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.Map;
import org.jlinalg.sequence.SeuratWilcoxon;
import static org.jlinalg.cli.SeuratDifferentialInputs.*;

/** Independent rank test on the actual test slot, with implicit sparse zeros. */
final class SeuratRankReplay {
    private final Layer layer;
    private final Group group;
    private final double[] x, y;

    static SeuratRankReplay forGroup(Map<String,Object> request, Prepared input, Group group) {
        if (!"wilcox".equals(request.get("test"))) return null;
        Object cap = request.get("max_cells_per_group");
        if (cap instanceof Number limit &&
                Math.max(group.numerator().length, group.denominator().length) > limit.longValue()) return null;
        return new SeuratRankReplay(input.foldLayer((String)request.get("test_slot")), group);
    }

    private SeuratRankReplay(Layer layer, Group group) {
        this.layer = layer;
        this.group = group;
        x = new double[group.numerator().length];
        y = new double[group.denominator().length];
    }

    private void extract(int feature, int[] indices, double[] target) {
        for (int i = 0; i < indices.length; i++) {
            int c = indices[i];
            int k = Arrays.binarySearch(layer.rows(), layer.pointers()[c], layer.pointers()[c+1], feature);
            target[i] = k < 0 ? 0.0 : layer.values()[k];
        }
    }

    void verify(int feature, double observed, String token, String adjusted, int totalFeatures) throws IOException {
        check();
        extract(feature, group.numerator(), x);
        extract(feature, group.denominator(), y);
        var result = SeuratWilcoxon.test(x, y);
        double expected = result.p();
        if (Double.isNaN(expected)) {
            if ("NaN".equals(token) && "NaN".equals(adjusted)) return;
        } else if (agrees(expected, observed) &&
                agrees(Math.min(1, expected * totalFeatures), SeuratDifferentialOutputs.extended(adjusted))) {
            return;
        }
        throw new IOException("Wilcoxon probability mismatch for " + group.code() + " f" + (feature + 1)
                + " (" + (result.exact() ? "exact" : "normal") + ", ties=" + result.ties()
                + "). Check the test slot, cell groups, R 4.6.1 base backend and upper-tail cancellation."
                + " Preserve the original capture and rerun into a new directory.");
    }

    // Relative comparison only. Never accept a nonzero tail as a structural zero.
    private static boolean agrees(double expected, double actual) {
        return Double.isFinite(expected) && Double.isFinite(actual) && expected >= 0 && expected <= 1
                && (expected == 0 ? actual == 0 : Math.abs(actual - expected) <= 1e-9 * expected);
    }
}
