/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;
import org.jlinalg.stats.SklearnPca;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class SklearnTsneTest {
    // Frozen numerical controls from single-threaded sklearn 1.1.3, 1.3.2 and 1.7.1
    // (NumPy 1.26.4, SciPy 1.13.1). Sample order and initial coordinates are fixed.
    private static double[][] observations() {
        double[][] data = new double[19][3];
        for (int i = 0; i < data.length; i++) {
            data[i][0] = i * .37 + Math.sin(i);
            data[i][1] = Math.cos(i * .7);
            data[i][2] = i % 5 * .23 + i * i * .008;
        }
        return data;
    }

    private static double[][] coordinates() {
        double[][] points = new double[19][2];
        for (int i = 0; i < points.length; i++) {
            points[i][0] = (float) (Math.sin(i * .61) * 1.7);
            points[i][1] = (float) (Math.cos(i * .23) * 1.3);
        }
        return points;
    }

    @Test void seededRandomAndVersionedPcaMatchOriginalInitialCoordinates() {
        var seeded = SklearnTsne.randomInitialization(3, 123);
        assertArrayEquals(new double[]{-1.08563065e-4f, 9.97345414e-5f}, seeded[0]);
        assertArrayEquals(new double[]{2.82978490e-5f, -1.50629465e-4f}, seeded[1]);
        var highSeed = SklearnTsne.randomInitialization(3, 4294967295L);
        assertArrayEquals(new double[]{6.4840860e-5f, 6.6932349e-5f}, highSeed[0]);
        assertArrayEquals(new double[]{1.1388774e-5f, 8.6762186e-5f}, highSeed[2]);
        assertThrows(IllegalArgumentException.class, () -> SklearnTsne.randomInitialization(1, 4294967296L));

        var modern = SklearnTsne.pcaInitialization(observations());
        var older = SklearnTsne.pcaInitialization(observations(), SklearnPca.Orientation.SAMPLE, true);
        var unscaled = SklearnTsne.pcaInitialization(observations(), SklearnPca.Orientation.SAMPLE, false);
        assertArrayEquals(new double[]{-1.6677742e-4, 4.5551689e-5}, modern[0], 3e-11);
        assertArrayEquals(new double[]{1.6677742e-4, -4.5551689e-5}, older[0], 3e-11);
        assertArrayEquals(new double[]{3.571825, -.97556776}, unscaled[0], 5e-7);
        assertThrows(IllegalArgumentException.class, () -> SklearnTsne.pcaInitialization(new double[5][2]));
    }

    @Test void sparseAffinitiesAndBarnesHutGradientsMatchOriginalAtFixedCoordinates() {
        var p = TsneAffinities.from(observations(), 2.5);
        assertEquals(8, p.neighbors());
        assertArrayEquals(new int[]{0, 1, 2, 4, 5, 6, 7, 11}, p.columns()[3]);
        assertArrayEquals(new double[]{.0015042853146518, .0020287616029497, .0037484320645446,
            .024318177078617, .015815460454086, .026867063663412, 2.0364468322809e-8, 3.1546733258308e-7},
            p.weights()[3], 2e-14);
        double sum = 0;
        float[][] weights = new float[p.weights().length][];
        for (int i = 0; i < weights.length; i++) {
            weights[i] = new float[p.weights()[i].length];
            for (int j = 0; j < weights[i].length; j++) {
                int neighbor = p.columns()[i][j];
                int reverse = Arrays.binarySearch(p.columns()[neighbor], i);
                assertNotEquals(neighbor, i);
                assertTrue(reverse >= 0);
                assertEquals(p.weights()[i][j], p.weights()[neighbor][reverse]);
                weights[i][j] = (float) p.weights()[i][j];
                sum += p.weights()[i][j];
            }
        }
        assertEquals(1, sum, 3e-15);
        float[] points = new float[2 * weights.length];
        double[][] initial = coordinates();
        for (int i = 0; i < points.length; i++) points[i] = (float) initial[i / 2][i % 2];
        float[][] expected = {
            {-.035392433f, -.035750262f, .0003756162f, -.0324041f, .048937857f, -.018588014f, .06360181f, .020603437f},
            {-.035406057f, -.03595753f, .00034426517f, -.0324311f, .048876863f, -.018592507f, .063538074f, .020626968f},
            {-.03580936f, -.037305728f, .00030700394f, -.033629928f, .048053876f, -.019224858f, .06255553f, .020137312f}
        };
        double[] expectedLoss = {1.5275951623916626, 1.5262705087661743, 1.5155398845672607};
        for (int a = 0; a <= 2; a++) {
            float[] gradient = new float[points.length];
            double loss = SklearnTsne.evaluate(points, p.columns(), weights, new TsneQuadTree(), a * .5f,
                                               new float[points.length], gradient, true);
            assertArrayEquals(expected[a], Arrays.copyOf(gradient, 8), 1e-7f);
            assertEquals(expectedLoss[a], loss, 1e-6);
        }
    }

    @Test void bothOptimizationPhasesMatchTheOriginalControlledTrace() {
        var inputs = observations();
        var initial = coordinates();
        var fit = SklearnTsne.fit(inputs, initial, 2.5, 300, .002, 12, .5);
        assertEquals(299, fit.iterationIndex());
        assertEquals(8, fit.neighbors());
        assertEquals("iteration-limit", fit.stopReason());
        assertEquals(.9809245467185974, fit.klDivergence(), 4e-5);
        assertArrayEquals(new double[]{.86297816, 1.2121891}, fit.coordinates()[0], 3e-5);
        assertArrayEquals(new double[]{.8603124, 1.2179166}, fit.coordinates()[3], 3e-5);
        assertArrayEquals(coordinates()[3], initial[3]);

        var empty = SklearnTsne.fit(inputs, initial, 2.5, 250, .002, 12, .5);
        assertEquals(250, empty.iterationIndex());
        assertEquals("empty-final-phase", empty.stopReason());
        assertEquals(Double.MAX_VALUE, empty.klDivergence());
    }

    @Test void indexedNeighborsRemainSparsePastDenseImplementationLimit() {
        int n = 2100;
        double[][] data = new double[n][2];
        for (int i = 0; i < n; i++) {
            data[i][0] = i + .01 * Math.sin(i);
            data[i][1] = .02 * Math.cos(i);
        }
        var affinities = TsneAffinities.from(data, 2);
        assertEquals(7, affinities.neighbors());
        int entries = 0;
        for (int i = 0; i < n; i++) {
            int[] neighbors = affinities.columns()[i];
            int adjacent = i + 1 < n ? i + 1 : i - 1;
            assertTrue(Arrays.binarySearch(neighbors, adjacent) >= 0);
            for (int j : neighbors) assertTrue(Math.abs(i - j) <= 7);
            entries += neighbors.length;
        }
        assertTrue(entries <= 2 * n * 7);
    }

    @Test void duplicateCoordinatesAndIterationBoundsAreExplicit() {
        double[][] data = {{0}, {0}, {1}, {2}};
        double[][] zeros = new double[4][2];
        var result = SklearnTsne.fit(data, zeros, 2, 300, 50, 12, .5);
        assertEquals("gradient-norm", result.stopReason());
        assertEquals(99, result.iterationIndex());
        assertArrayEquals(zeros[0], result.coordinates()[0]);
        assertThrows(IllegalArgumentException.class, () -> SklearnTsne.fit(data, zeros, 4, 300, 50, 12, .5));
        assertThrows(IllegalArgumentException.class, () -> SklearnTsne.fit(data, zeros, 2, 249, 50, 12, .5));
    }
}
