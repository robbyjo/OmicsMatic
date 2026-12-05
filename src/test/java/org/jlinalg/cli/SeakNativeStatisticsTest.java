package org.jlinalg.cli;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class SeakNativeStatisticsTest {
    private final double[] y = new double[18];
    private final double[] binary = new double[18];
    private final double[][] x = new double[18][2];
    private final double[][] scores = new double[18][3];
    private final double[][] single = new double[18][1];
    private final double[][] condition = new double[18][1];

    SeakNativeStatisticsTest() {
        for (int i = 0; i < y.length; i++) {
            y[i] = 1 + 0.13 * i + (i * 7 % 11) / 7.0;
            binary[i] = i * 7 % 11 < 5 ? 1 : 0;
            x[i] = new double[]{i % 3, i * 3 % 5};
            scores[i] = new double[]{i * 2 % 7 == 0 ? 1 : 0, i % 4, (i * 5 % 8) / 4.0};
            single[i][0] = scores[i][0];
            condition[i][0] = i % 2;
        }
    }

    @Test void quantitativeKernelAndSingletonMatchSeak() {
        var model = SeakNativeStatistics.fit(y, x, false);
        var result = model.test(scores, null, "auto");
        assertEquals(12.682274788528781, result.statistic(), 2e-12);
        assertArrayEquals(new double[]{1.23050955, 2.00445821, 13.38896299}, result.eigenvalues(), 6e-9);
        assertEquals("davies", result.method());
        assertEquals(0.41759076692466224, result.pvalue(), 2e-12);
        assertEquals(0.410381303220049, model.test(scores, null, "saddle").pvalue(), 2e-12);
        assertTrue(Double.isNaN(result.beta()));
        var one = model.test(single, null, "davies");
        assertEquals("singleton-chi2", one.method());
        assertEquals(0.7130961797098136, one.pvalue(), 2e-12);
        assertEquals(-0.23102003, one.beta(), 6e-9);
        assertEquals(0.41912205, one.variance(), 6e-9);
    }

    @Test void quantitativeG2UsesOriginalSchurAndSingularFallback() {
        var model = SeakNativeStatistics.fit(y, x, false);
        var result = model.test(scores, condition, "auto");
        assertEquals(7.841357859702287, result.statistic(), 2e-12);
        assertEquals(0.5341455688775968, result.pvalue(), 2e-12);
        double[][] copies = new double[condition.length][2];
        for (int i = 0; i < copies.length; i++) {
            copies[i][0] = copies[i][1] = condition[i][0];
        }
        var singular = model.test(scores, copies, "saddle");
        assertEquals(0.5201601896050082, singular.pvalue(), 2e-12);
        assertTrue(singular.warnings().stream().anyMatch(s -> s.contains("Moore")));
    }

    @Test void binaryKernelAndSingletonMatchOriginalLogit() {
        var model = SeakNativeStatistics.fit(binary, x, true);
        var result = model.test(scores, null, "davies");
        assertEquals(7.777985196218421, result.statistic(), 2e-12);
        assertArrayEquals(new double[]{0.22837599, 0.38747173, 2.41893090}, result.eigenvalues(), 6e-9);
        assertEquals(0.08677794304690689, result.pvalue(), 2e-12);
        assertEquals(0.08892749982507425, model.test(scores, null, "saddle").pvalue(), 2e-12);
        assertEquals(0.6060171164118868, model.test(single, null, "auto").pvalue(), 2e-12);
        assertThrows(IllegalArgumentException.class, () -> model.test(scores, condition, "auto"));
    }

    @Test void preservesSourceRankZeroAndInterceptConventions() {
        double[][] zero = new double[y.length][1];
        double[][] constant = new double[y.length][1];
        for (double[] row : constant) {
            row[0] = 4;
        }
        var emptyDesign = SeakNativeStatistics.fit(y, null, false);
        var explicit = SeakNativeStatistics.fit(y, constant, false);
        assertEquals(emptyDesign.test(scores, null, "saddle").pvalue(),
                explicit.test(scores, null, "saddle").pvalue(), 1e-12);
        var uninformative = explicit.test(zero, null, "auto");
        assertEquals(0, uninformative.statistic());
        assertEquals(1, uninformative.pvalue());
        assertEquals("zero-statistic", uninformative.method());
        assertTrue(Double.isNaN(uninformative.beta()));
        assertFalse(uninformative.warnings().isEmpty());
    }

    @Test void preservedOriginalAs155CdfAndZeroTail() {
        assertEquals(0.3577677662543304, SeakNativeDavies.survival(3, new double[]{1, 2}), 2e-14);
        assertEquals(0.9817550511945226, SeakNativeDavies.survival(0.1, new double[]{0.25, 0.75, 1}), 2e-14);
        assertEquals(0.25671985069552516, SeakNativeDavies.survival(5.3, new double[]{0.01, 0.05, 1, 3}), 2e-14);
        assertEquals(0, SeakNativeDavies.survival(22, new double[]{0.1, 0.2, 0.3}));
    }

    @Test void rejectsInvalidOrSeparatedBinaryAndNonfiniteInput() {
        assertThrows(IllegalArgumentException.class, () -> SeakNativeStatistics.fit(y, x, true));
        assertThrows(IllegalArgumentException.class, () -> SeakNativeStatistics.fit(new double[18], x, true));
        assertThrows(IllegalArgumentException.class, () -> SeakNativeStatistics.fit(binary, singleColumn(binary), true));
        double[][] bad = new double[18][1];
        bad[0][0] = Double.NaN;
        assertThrows(IllegalArgumentException.class, () -> SeakNativeStatistics.test(y, x, bad, null, false, "auto"));
    }

    private static double[][] singleColumn(double[] a) {
        double[][] result = new double[a.length][1];
        for (int i = 0; i < a.length; i++) {
            result[i][0] = a[i];
        }
        return result;
    }
}
