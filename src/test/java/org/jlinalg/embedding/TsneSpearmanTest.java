/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.embedding.Tsne.Metric.*;

class TsneSpearmanTest {
    private static final double[][] X = {
        {-0., 0., 3, 2}, {3, 1, 2, 4}, {2, 3, 4, 1}, {4, 3, 2, 1}, {1, 2, 3, 4}
    };

    @Test void chordMatchesUnitNormMidranksIncludingSignedZero() {
        double[][] ranks = {{-2,-2,3,1}, {1,-3,-1,3}, {-1,1,3,-3}, {3,1,-1,-3}, {-3,-1,1,3}};
        for (double[] row : ranks) {
            double norm = Math.sqrt(java.util.Arrays.stream(row).map(x -> x*x).sum());
            for (int j=0; j<4; j++) row[j] /= norm;
        }
        var expected = Tsne.jointProbabilities(ranks, 3.25);
        var actual = Tsne.jointProbabilities(X, 3.25, SPEARMAN_CHORD);
        for (int i=0; i<X.length; i++) assertArrayEquals(expected[i], actual[i], 1e-10);
        assertEquals(-0., X[0][0]);
    }

    @Test void monotoneRescalingAndMetricChoice() {
        double[][] transformed = {{5,5,999,6}, {4,-20,-3,6}, {9,10,11,0}, {0,-1,-2,-3}, {10,20,30,40}};
        var p = Tsne.jointProbabilities(X, 3.25, SPEARMAN);
        var q = Tsne.jointProbabilities(transformed, 3.25, SPEARMAN);
        var chord = Tsne.jointProbabilities(X, 3.25, SPEARMAN_CHORD);
        double mass=0, diff=0;
        for (int i=0; i<X.length; i++) {
            assertArrayEquals(p[i], q[i]);
            assertEquals(0, p[i][i]);
            for (int j=0; j<X.length; j++) {
                assertEquals(p[i][j], p[j][i]);
                mass += p[i][j];
                diff += Math.abs(chord[i][j]-p[i][j]);
            }
        }
        assertEquals(1, mass, 1e-12);
        assertTrue(diff>0.001);
    }

    @Test void defaultIsStillEuclidean() {
        var a = Tsne.jointProbabilities(X, 3.25);
        var b = Tsne.jointProbabilities(X, 3.25, EUCLIDEAN);
        for (int i=0; i<X.length; i++) assertArrayEquals(a[i], b[i]);
    }

    @Test void rejectUndefinedCorrelationAndImpossibleSettings() {
        var x = new double[][] {{3,2},{9,9},{1,2}};
        assertThrows(IllegalArgumentException.class, () -> Tsne.jointProbabilities(x, 2, SPEARMAN));
        assertThrows(IllegalArgumentException.class, () -> Tsne.jointProbabilities(X, 5, SPEARMAN));
        assertThrows(IllegalArgumentException.class, () -> Tsne.checkSize(1001,400,SPEARMAN));
        assertThrows(IllegalArgumentException.class, () -> Tsne.checkSize(1000,400,EUCLIDEAN));
        assertDoesNotThrow(() -> Tsne.checkSize(1000,400,SPEARMAN));
    }
}
