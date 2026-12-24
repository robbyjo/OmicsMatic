/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;

/** Seurat CellCycleScoring on one supplied, normalized genes-by-cells layer. */
public final class SeuratCellCycle {
    private SeuratCellCycle() {}

    /** Retain the two module scores as well as the call and optional regression contrast. */
    public record Assignment(double sScore, double g2mScore) {
        public Assignment {
            if (!Double.isFinite(sScore) || !Double.isFinite(g2mScore)
                    || !Double.isFinite(sScore - g2mScore))
                throw new IllegalArgumentException("Check nonfinite cell-cycle scores or contrast overflow");
        }

        /** Seurat resolves two strictly negative scores before testing for a tie. */
        public String phase() {
            if (sScore < 0 && g2mScore < 0) return "G1";
            if (sScore == g2mScore) return "Undecided";
            return sScore > g2mScore ? "S" : "G2M";
        }

        /** Continuous S minus G2M covariate. No regression is applied. */
        public double difference() { return sScore - g2mScore; }
    }

    /**
     * Score complete, ordered S and G2M lists of zero-based feature indices. A null
     * control count uses the shorter supplied list. Keep all pool genes in the layer.
     * The output has one assignment per input column, in input order.
     */
    public static Assignment[] score(double[][] expression, int[] s, int[] g2m, int bins,
                                     Integer controls, int seed) {
        for (int[] set : new int[][] {s, g2m}) {
            if (set == null || set.length < 2 || Arrays.stream(set).distinct().count() != set.length)
                throw new IllegalArgumentException("Supply at least two distinct genes per phase without repeats");
        }
        int ctrl = controls == null ? Math.min(s.length, g2m.length) : controls;
        double[][] scores = SeuratModuleScore.score(expression, new int[][] {s, g2m}, bins, ctrl, seed).scores();
        Assignment[] result = new Assignment[scores[0].length];
        for (int i = 0; i < result.length; i++) result[i] = new Assignment(scores[0][i], scores[1][i]);
        return result;
    }
}
