/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class ParallelDistDtwTest {
    private static final String[] PATTERNS = {
            "symmetric1", "symmetric2", "symmetricP0", "symmetricP05", "symmetricP1", "symmetricP2",
            "asymmetric", "asymmetricP0", "asymmetricP05", "asymmetricP1", "asymmetricP2"
    };
    private static final double[] X = {9, 5, 4, 11, 8, 8, 2, 9};
    private static final double[] Y = {0, 3, 11, 1, 2, 2, 6, 9};
    // Independent full-grid recurrence with the second row as the query.
    private static final double[] FULL = {22, 26, 26, 28, 37, 57, 17, 14, 16.5, 20.5, 31};

    @Test void asymmetricStepsDependOnRowOrder() {
        double[] reversed = {22, 26, 26, 28, 37, 57, 21, 18, 119.0 / 6, 23, 95.0 / 3};
        for (int i = 0; i < PATTERNS.length; i++) {
            String pattern = PATTERNS[i];
            assertEquals(FULL[i], ParallelDistDtw.distance(X, Y, pattern, "none", -1), 1e-12, pattern);
            assertEquals(reversed[i], ParallelDistDtw.distance(Y, X, pattern, "none", -1), 1e-12, pattern);
            assertEquals(FULL[i] / 8, ParallelDistDtw.distance(X, Y, pattern, "n", -1), 1e-12, pattern);
            assertEquals(FULL[i] / 16, ParallelDistDtw.distance(X, Y, pattern, "n+m", -1), 1e-12, pattern);
        }
    }

    @Test void windowLimitsEndpointsOfCompoundSteps() {
        double[] narrow = {28, 44, 44, 44, 44, 57, 26, 26, 26.5, 26.5, 31};
        for (int i = 0; i < PATTERNS.length; i++) {
            String pattern = PATTERNS[i];
            int diagonal = i > 0 && i < 6 ? 79 : 44;
            assertEquals(diagonal, ParallelDistDtw.distance(X, Y, pattern, "none", 0), 0, pattern);
            assertEquals(narrow[i], ParallelDistDtw.distance(X, Y, pattern, "none", 1), 1e-12, pattern);
            assertEquals(FULL[i], ParallelDistDtw.distance(X, Y, pattern, "none", Integer.MAX_VALUE), 1e-12, pattern);
        }
    }

    @Test void pathLengthUsesPackageIndexOrderAndEdgeRules() {
        int[] lengths = {11, 12, 12, 0, 11, 9, 10, 13, 0, 10, 9};
        for (int i = 0; i < PATTERNS.length; i++) {
            String pattern = PATTERNS[i];
            if (lengths[i] == 0) {
                assertThrows(IllegalArgumentException.class,
                        () -> ParallelDistDtw.distance(X, Y, pattern, "path.length", -1));
            } else {
                assertEquals(FULL[i] / lengths[i],
                        ParallelDistDtw.distance(X, Y, pattern, "path.length", -1), 1e-12, pattern);
            }
        }
        // Even symmetric1's length divisor can depend on row order.
        assertEquals(22.0 / 9, ParallelDistDtw.distance(Y, X, "symmetric1", "path.length", -1), 1e-12);
        double[] a = {1, 1, 1, 1, 1}, b = {2, 2, 2, 2, 2};
        assertEquals(5.0 / 7, ParallelDistDtw.distance(a, b, "symmetric1", "path.length", -1), 1e-12);
    }

    @Test void singletonsHaveOnlyInitialCost() {
        for (String pattern : PATTERNS) {
            assertEquals(3, ParallelDistDtw.distance(new double[]{2}, new double[]{5}, pattern, "none", 0));
            assertEquals(1.5, ParallelDistDtw.distance(new double[]{2}, new double[]{5}, pattern, "n+m", -1));
        }
    }

    @Test void rejectsUndefinedNormalizationAndMalformedRows() {
        assertThrows(IllegalArgumentException.class, () -> ParallelDistDtw.validate("symmetric1", "path.length", -1, 1));
        assertThrows(IllegalArgumentException.class, () -> ParallelDistDtw.validate("symmetric1", "path.length", 1, 8));
        assertThrows(IllegalArgumentException.class, () -> ParallelDistDtw.validate("symmetric1", "sum", -1, 8));
        assertThrows(IllegalArgumentException.class, () -> ParallelDistDtw.validate("unknown", "none", -1, 8));
        assertThrows(IllegalArgumentException.class, () -> ParallelDistDtw.validate("symmetric1", "n", -2, 8));
        assertThrows(IllegalArgumentException.class, () -> ParallelDistDtw.validate("symmetric1", "n", -1, 0));
        assertThrows(IllegalArgumentException.class,
                () -> ParallelDistDtw.distance(X, new double[2], "symmetric1", "n", -1));
        double[] invalid = X.clone();
        invalid[3] = Double.NaN;
        assertThrows(IllegalArgumentException.class,
                () -> ParallelDistDtw.distance(invalid, Y, "symmetric1", "n", -1));
    }

    @Test void narrowBandHandlesLongSeries() {
        double[] x = new double[50_000], y = new double[x.length];
        Arrays.fill(y, 2);
        assertEquals(2, ParallelDistDtw.distance(x, y, "symmetric1", "n", 1));
    }
}
