/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class MarginalComparisonsTest {
    private static double[][] correlated() {
        // A shared random offset cancels from every contrast, leaving unit SE.
        return new double[][]{{.75, .25, .25}, {.25, .75, .25}, {.25, .25, .75}};
    }

    @Test void tukeyMatchesBalancedBaseRFixtureWithSharedOffsetAndReversedSigns() {
        var pairs = MarginalComparisons.compare(new double[]{3, 4, 7}, correlated(), 12, "tukey", .05);
        // Reference values from stats/tukey/expected.tsv, case "balanced".
        double[] differences = {-1, -4, -3};
        double[] adjusted = {.59077060832039585, .0046340805717429712, .027721915580254053};
        assertEquals(3, pairs.size());
        for (int k = 0; k < pairs.size(); k++) {
            var row = pairs.get(k);
            assertEquals(k == 2 ? 1 : 0, row.first());
            assertEquals(k == 0 ? 1 : 2, row.second());
            assertEquals(differences[k], row.estimate());
            assertEquals(1, row.se());
            assertEquals(differences[k], row.t());
            assertEquals(adjusted[k], row.adjusted(), 1e-7);
            assertEquals(differences[k] - 2.667863652132748, row.lower(), 1e-6);
            assertEquals(differences[k] + 2.667863652132748, row.upper(), 1e-6);
        }
    }

    @Test void pointwiseBonferroniAndSidakMatchClosedFormWithTwoDegrees() {
        double alpha = .05;
        double p = 1 - 4 / Math.sqrt(18);
        for (String method : new String[]{"none", "sidak", "bonferroni"}) {
            var pairs = MarginalComparisons.compare(new double[]{0, 4, 4}, correlated(), 2, method, alpha);
            var first = pairs.get(0);
            double tail = switch (method) {
                case "sidak" -> 1 - Math.cbrt(1 - alpha);
                case "bonferroni" -> alpha / 3;
                default -> alpha;
            };
            double critical = Math.sqrt(2) * (1 - tail) / Math.sqrt(tail * (2 - tail));
            double expected = switch (method) {
                case "sidak" -> 1 - Math.pow(1 - p, 3);
                case "bonferroni" -> 3 * p;
                default -> p;
            };
            assertEquals(p, first.p(), 1e-13);
            assertEquals(expected, first.adjusted(), 1e-13);
            assertEquals(-4 - critical, first.lower(), 1e-10);
            assertEquals(-4 + critical, first.upper(), 1e-10);
            assertEquals(1, pairs.get(2).p());
            assertEquals(1, pairs.get(2).adjusted());
        }
    }

    @Test void singularCovarianceIsValidWithPositiveContrastVariances() {
        double[][] covariance = {{1, 2, 0}, {2, 4, 0}, {0, 0, 0}};
        var pairs = MarginalComparisons.compare(new double[]{3, 0, 1}, covariance, 7.5, "none", .1);
        assertEquals(1, pairs.get(0).se());
        assertEquals(1, pairs.get(1).se());
        assertEquals(2, pairs.get(2).se());
        assertEquals(-.5, pairs.get(2).t());
        assertEquals(2, covariance[0][1]);
    }

    @Test void twoLevelsReduceToASingleTwoSidedTestWithNegativeCovariance() {
        double[] means = {2, 0};
        double[][] covariance = {{1, -1}, {-1, 1}};
        for (String method : new String[]{"tukey", "none", "sidak", "bonferroni"}) {
            var pair = MarginalComparisons.compare(means, covariance, 2, method, .05).get(0);
            assertEquals(2, pair.se());
            assertEquals(1 - 1 / Math.sqrt(3), pair.p(), 1e-13);
            assertEquals(pair.p(), pair.adjusted());
            assertEquals(2 + 2 * 4.302652729749462, pair.upper(), 1e-10);
        }
    }

    @Test void tinySidakAndBonferroniTailsRemainPositive() {
        for (String method : new String[]{"sidak", "bonferroni"}) {
            var row = MarginalComparisons.compare(new double[]{1e12, 0, 0}, correlated(), 2, method, .05).get(0);
            assertEquals(1e-24, row.p(), 1e-36);
            assertEquals(3e-24, row.adjusted(), 1e-35);
        }
    }

    @Test void rejectsInvalidCovarianceIncludingIndefiniteMatrixWithPositivePairVariances() {
        for (double[][] bad : new double[][][]{
                null, {{1}}, {{1, 0}, null}, {{1, 0}, {0}}, {{1, .5}, {.4, 1}},
                {{1, Double.NaN}, {Double.NaN, 1}}, {{Double.POSITIVE_INFINITY, 0}, {0, 1}},
                {{-1, 0}, {0, 2}}, {{0, .1}, {.1, 1}}, {{1, -2}, {-2, 1}},
                {{1, 1}, {1, 1}}, {{Double.MAX_VALUE, 0}, {0, Double.MAX_VALUE}}}) {
            assertThrows(IllegalArgumentException.class,
                    () -> MarginalComparisons.compare(new double[]{1, 2}, bad, 10, "none", .05));
        }
        // Every two-by-two principal minor is positive, yet a full eigenvalue is negative.
        double[][] indefinite = {{1, -.75, -.75}, {-.75, 1, -.75}, {-.75, -.75, 1}};
        assertThrows(IllegalArgumentException.class,
                () -> MarginalComparisons.compare(new double[]{0, 1, 2}, indefinite, 10, "none", .05));
    }

    @Test void rejectsInvalidFamilyParametersAndOverflow() {
        double[] means = {1, 2, 3};
        for (String method : new String[]{null, "Tukey", "holm", ""})
            assertThrows(IllegalArgumentException.class,
                    () -> MarginalComparisons.compare(means, correlated(), 10, method, .05));
        for (double df : new double[]{1.99, Double.POSITIVE_INFINITY, Double.NaN})
            assertThrows(IllegalArgumentException.class,
                    () -> MarginalComparisons.compare(means, correlated(), df, "none", .05));
        for (double alpha : new double[]{0, 1, Double.NaN, Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,
                    () -> MarginalComparisons.compare(means, correlated(), 10, "none", alpha));
        for (double[] bad : new double[][]{null, {}, {1}, {1, 2, Double.NaN}, {Double.MAX_VALUE, -Double.MAX_VALUE, 0}})
            assertThrows(IllegalArgumentException.class,
                    () -> MarginalComparisons.compare(bad, correlated(), 10, "none", .05));
        assertThrows(IllegalArgumentException.class,
                () -> MarginalComparisons.compare(new double[513], new double[513][513], 10, "none", .05));
    }
}
