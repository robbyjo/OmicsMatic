/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.util.Map;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.ForestMetrics.*;

class ForestMetricsTest {
    @Test void scoresErrorsAndSquaredPearsonCorrelationWithoutChangingRows() throws IOException {
        double[] actual = {0, 1, 2}, fitted = {0, 2, 1};
        var result = regression(actual, fitted);
        assertEquals(Math.sqrt(2.0 / 3), result.get("rmse"), 1e-15);
        assertEquals(2.0 / 3, result.get("mae"), 1e-15);
        assertEquals(.25, result.get("r_squared"), 1e-15);
        assertArrayEquals(new double[]{0, 1, 2}, actual);
        assertArrayEquals(new double[]{0, 2, 1}, fitted);
        assertEquals(1, regression(actual, new double[]{9, 7, 5}).get("r_squared"), 1e-15);
    }

    @Test void keepsErrorsButOmitsUndefinedCorrelation() throws IOException {
        assertEquals(Map.of("mae", 0.0, "rmse", 0.0), regression(new double[]{1}, new double[]{1}));
        assertEquals(Map.of("mae", 1.0, "rmse", 1.0), regression(new double[]{1, 3}, new double[]{2, 2}));
        assertFalse(regression(new double[]{5, 5}, new double[]{1, 3}).containsKey("r_squared"));
    }

    @Test void scalesBeforeSquaringAndPreservesVariationAtLargeOffsets() throws IOException {
        for (double scale : new double[]{1e-300, 1e300}) {
            var result = regression(new double[]{0, scale, 2 * scale}, new double[]{0, 2 * scale, scale});
            assertEquals(Math.sqrt(2.0 / 3), result.get("rmse") / scale, 1e-15);
            assertEquals(2.0 / 3, result.get("mae") / scale, 1e-15);
            assertEquals(.25, result.get("r_squared"), 1e-15);
        }
        double x = 1e200, u = Math.ulp(x);
        var shifted = regression(new double[]{x, x + u, x + 2*u}, new double[]{0, 2, 1});
        assertEquals(.25, shifted.get("r_squared"), 1e-15);
    }

    @Test void handlesExtremeRangesAndDistinguishesFinalOverflow() throws IOException {
        double m = Double.MAX_VALUE;
        double[] actual = {m, -m, 0, 0};
        var result = regression(actual, new double[]{-m, -m, 0, 0});
        assertEquals(m, result.get("rmse"), 0);
        assertEquals(m / 2, result.get("mae"), 0);
        assertEquals(0, result.get("r_squared"), 0);
        assertEquals(1, regression(actual, actual).get("r_squared"), 1e-15);
        assertThrows(IOException.class, () -> regression(new double[]{m}, new double[]{-m}));
    }

    @Test void validatesRegressionShapesAndNumericalInputs() {
        double[] x = {1};
        assertThrows(IOException.class, () -> regression(null, x));
        assertThrows(IOException.class, () -> regression(x, null));
        assertThrows(IOException.class, () -> regression(new double[0], new double[0]));
        assertThrows(IOException.class, () -> regression(x, new double[2]));
        for (double value : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            assertThrows(IOException.class, () -> regression(new double[]{value}, x));
            assertThrows(IOException.class, () -> regression(x, new double[]{value}));
        }
    }

    @Test void awardsHalfCreditToTiedPairsAndUsesDeclaredPositiveClass() throws IOException {
        int[] actual = {0, 1, 0, 1, 0}, predicted = {0, 0, 1, 1, 0};
        double[][] probabilities = {{.8, .2}, {.5, .5}, {.5, .5}, {.3, .7}, {.5, .5}};
        var result = classification(actual, predicted, probabilities, 0);
        assertEquals(.6, result.get("accuracy"), 1e-15);
        assertEquals(7.0 / 12, result.get("macro_recall"), 1e-15);
        // Positive scores .8, .5, .5 against .5, .3 give four wins and two ties.
        assertEquals(5.0 / 6, result.get("auc"), 1e-15);
        assertEquals(2.0 / 3, result.get("precision"), 1e-15);
        assertEquals(2.0 / 3, result.get("recall"), 1e-15);
        assertEquals(2.0 / 3, result.get("f1"), 1e-15);
        assertEquals(.5, classification(actual, predicted, probabilities, 1).get("recall"), 1e-15);
        assertArrayEquals(new int[]{0, 1, 0, 1, 0}, actual);
        assertArrayEquals(new double[]{.8, .2}, probabilities[0]);
    }

    @Test void countsSignedZeroAsATieAndLeavesHardPredictionsAlone() throws IOException {
        int[] labels = {0, 1};
        double[][] p = {{1, -0.0}, {1, 0.0}};
        var result = classification(labels, new int[]{0, 0}, p, 1);
        assertEquals(.5, result.get("auc"), 0);
        assertEquals(.5, result.get("macro_recall"), 0);
        assertFalse(result.containsKey("precision"));
        assertEquals(0, result.get("recall"), 0);
        assertEquals(0, result.get("f1"), 0);
    }

    @Test void ranksScoresIndependentlyOfTheClassificationThreshold() throws IOException {
        int[] labels = {1, 0, 1}, guesses = {1, 1, 1};
        var result = classification(labels, guesses, new double[][]{{.2, .8}, {.3, .7}, {.1, .9}}, 1);
        assertEquals(1, result.get("auc"), 0);
        assertEquals(.8, result.get("f1"), 1e-15);
        assertEquals(2.0 / 3, result.get("precision"), 1e-15);
        assertEquals(1, result.get("recall"), 0);
        assertEquals(0, classification(labels, guesses,
                new double[][]{{.3, .7}, {.1, .9}, {.2, .8}}, 1).get("auc"), 0);
    }

    @Test void reportsOnlyDefinedMetricsWhenAClassIsAbsent() throws IOException {
        int[] labels = {0, 0};
        double[][] p = {{1, 0}, {.75, .25}};
        assertEquals(Map.of("accuracy", 1.0), classification(labels, labels, p, 1));
        assertEquals(Map.of("accuracy", .5, "precision", 0.0, "f1", 0.0),
                classification(labels, new int[]{0, 1}, p, 1));
        assertEquals(Map.of("accuracy", 1.0, "precision", 1.0, "recall", 1.0, "f1", 1.0),
                classification(labels, labels, p, 0));
    }

    @Test void weightsClassesEquallyForMacroRecall() throws IOException {
        int[] actual = {0, 0, 1, 2}, predicted = {0, 0, 2, 2};
        double[][] p = {{1, 0, 0}, {.9, .1, 0}, {.2, .2, .6}, {.2, .3, .5}};
        var result = classification(actual, predicted, p, -1);
        assertEquals(Map.of("accuracy", .75, "macro_recall", 2.0 / 3), result);
    }

    @Test void validatesClassesAndProbabilityShape() {
        int[] labels = {0, 1};
        double[][] p = {{1, 0}, {0, 1}};
        assertThrows(IOException.class, () -> classification(null, labels, p, 1));
        assertThrows(IOException.class, () -> classification(labels, null, p, 1));
        assertThrows(IOException.class, () -> classification(labels, labels, null, 1));
        assertThrows(IOException.class, () -> classification(new int[0], new int[0], new double[0][], 1));
        assertThrows(IOException.class, () -> classification(labels, new int[1], p, 1));
        for (int bad : new int[]{-2, 2}) {
            assertThrows(IOException.class, () -> classification(labels, labels, p, bad));
            assertThrows(IOException.class, () -> classification(labels, new int[]{0, bad}, p, 1));
            assertThrows(IOException.class, () -> classification(new int[]{bad, 1}, labels, p, 1));
        }
        for (double[][] bad : new double[][][]{ {{1, 0}}, {{1}, {1}}, {null, {0, 1}}, {{0, 1}, null},
                {{0, 1}, {0, 1, 0}}, {{0, 1}, {.5, .4}}, {{.4, .7}, {0, 1}}, {{0, 1}, {-.1, 1.1}},
                {{Double.NaN, 0}, {1, 0}}, {{1, 0}, {Double.POSITIVE_INFINITY, 1}} }) {
            assertThrows(IOException.class, () -> classification(labels, labels, bad, 1));
        }
    }
}
