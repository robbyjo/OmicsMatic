/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;
import org.junit.jupiter.api.Test;

class SklearnPlsTest {
    private static final double[][] X = {{2,4,-1}, {0,3,0}, {5,1,2}, {3,8,-2}, {6,5,7}, {8,2,9}};
    private static final double[][] Y = {{3,9}, {4,2}, {2,6}, {5,5}, {-1,3}, {0,4}};
    private static final double[][] NEW_X = {{5,4,3}, {2,7,4}};

    @Test void reproducesTwoResponseReferenceScoresPredictionsAndImportance() {
        // Values from independent pinned scikit-learn 1.3.2 and 1.7.1 PLSRegression fits.
        for (String version : List.of("1.3.0", "1.3.2", "1.7.1")) {
            var fit = SklearnPls.fit(X, Y, 2, true, 500, 1e-6, version);
            assertArrayEquals(new int[]{4,4}, fit.iterations());
            assertTrue(fit.warnings().isEmpty());
            assertArrayEquals(new double[]{1.8064981781797447,4.831659857795384}, fit.predict(NEW_X)[0], 1e-12);
            assertArrayEquals(new double[]{1.8812643190948155,1.981194867447409}, fit.predict(NEW_X)[1], 1e-12);
            assertArrayEquals(new double[]{-0.5191773561618055,1.2292714215907112}, fit.transformX(NEW_X)[1], 1e-12);
            assertArrayEquals(new double[]{0.444766892009959,-1.741897317802805}, fit.transformY(Y)[0], 1e-12);
            assertArrayEquals(new double[]{-1.194318832191327,-1.222827078523328}, fit.yScores()[0], 1e-12);
            assertArrayEquals(new double[]{0.5979692172387431,-0.46719804896226075}, fit.xRotations()[0], 1e-12);
            assertArrayEquals(new double[]{1.0107022452154009,0.6373071918148411,1.2539220529114357},
                    fit.vip(), 1e-12);
            double[] expected = version.equals("1.7.1")
                    ? new double[]{-0.16638552540787668,-0.01380919093142577,-0.3829628625142818}
                    : new double[]{-0.4822310667596432,-0.03429205181156209,-1.7254591410758453};
            assertArrayEquals(expected, fit.coefficients()[0], 1e-12);
        }
        assertArrayEquals(new double[]{2,4,-1}, X[0]);
        assertArrayEquals(new double[]{3,9}, Y[0]);
    }

    @Test void singleTargetCanStopAfterOneComponentAndRetainsRequestedShape() {
        double[][] one = {{-1,10},{0,10},{1,10}};
        double[][] y = {{1},{3},{5}};
        var fit = SklearnPls.fit(one, y, 2, false, 500, 1e-6, "1.7.1");
        assertArrayEquals(new int[]{1}, fit.iterations());
        assertEquals(2, fit.xScores()[0].length);
        assertTrue(fit.warnings().get(0).contains("residual is constant"));
        assertArrayEquals(new double[]{2,0}, fit.coefficients()[0], 1e-12);
        assertArrayEquals(new double[]{Math.sqrt(2),0}, fit.vip(), 1e-12);
        assertArrayEquals(new double[]{7}, fit.predict(new double[][]{{2,10}})[0], 1e-12);
    }

    @Test void constantResponseRetainsInterceptAndUndefinedVip() {
        var y = new double[][]{{4,-2},{4,-2},{4,-2},{4,-2},{4,-2},{4,-2}};
        var fit = SklearnPls.fit(X, y, 2, true, 500, 1e-6, "1.7.1");
        assertEquals(0, fit.iterations().length);
        assertEquals(2, fit.warnings().size());
        assertArrayEquals(new double[]{4,-2}, fit.predict(NEW_X)[0], 0);
        assertArrayEquals(new double[]{1,1}, fit.yStd(), 0);
        assertArrayEquals(new double[]{0,0}, fit.transformX(NEW_X)[0], 0);
        for (double value : fit.vip()) assertTrue(Double.isNaN(value));
    }

    @Test void exposesIterationLimitAndReleaseSpecificWideMatrixBounds() {
        var limited = SklearnPls.fit(X, Y, 2, false, 1, 0, "1.7.1");
        assertEquals(2, limited.warnings().size());
        assertArrayEquals(new int[]{1,1}, limited.iterations());
        assertTrue(limited.warnings().get(0).contains("iteration limit"));
        double[][] wide = {{1,1,1},{2,3,4}};
        double[][] y = {{1},{1}};
        assertEquals(3, SklearnPls.fit(wide,y,3,true,500,1e-6,"1.3.2").xScores()[0].length);
        assertThrows(IllegalArgumentException.class, () -> SklearnPls.fit(wide,y,3,true,500,1e-6,"1.7.1"));
    }

    @Test void rejectsMalformedDataAndUndefinedCovarianceDirections() {
        assertThrows(IllegalArgumentException.class, () -> SklearnPls.fit(X,Y,2,true,0,1e-6,"1.7.1"));
        assertThrows(IllegalArgumentException.class, () -> SklearnPls.fit(X,Y,2,true,5,Double.NaN,"1.7.1"));
        assertThrows(IllegalArgumentException.class, () -> SklearnPls.fit(new double[][]{{1},{1}},
                new double[][]{{0},{1}},1,true,500,1e-6,"1.7.1"));
        var fit = SklearnPls.fit(X,Y,1,true,500,1e-6,"1.7.1");
        assertThrows(IllegalArgumentException.class, () -> fit.predict(new double[][]{{1,2}}));
        assertThrows(IllegalArgumentException.class, () -> fit.transformY(new double[][]{{1,Double.NaN}}));
    }
}
