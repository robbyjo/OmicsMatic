/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import org.junit.jupiter.api.Test;

class TwinAceModelTest {
    private static final double EPS = 2e-9;
    private static final double NORMAL = Math.log(2 * Math.PI) + 1;

    private record Data(double[][] y, double[][][] x, boolean[] mz) {
        TwinAceModel.Fit fit(String components) throws IOException {
            return TwinAceModel.fit(y, x, mz, components);
        }
    }

    // Four balanced signs per zygosity give exactly the requested covariance, with zero
    // cross-products between each outcome residual and either twin's predictor.
    private static Data balanced(double total, double mzCov, double dzCov, boolean singletons) {
        int n = singletons ? 10 : 8;
        double[][] y = new double[n][2];
        double[][][] x = new double[n][2][2];
        boolean[] mz = new boolean[n];
        for (int i = 0; i < 8; i++) {
            mz[i] = i < 4;
            double cov = mz[i] ? mzCov : dzCov;
            int s = (i & 1) == 0 ? 1 : -1, d = (i & 2) == 0 ? 1 : -1;
            double sum = s * Math.sqrt((total + cov) / 2);
            double diff = d * Math.sqrt((total - cov) / 2);
            x[i][0] = new double[] {1, s * d};
            x[i][1] = new double[] {1, 2 * s * d + 1};
            y[i][0] = 10 + 3 * x[i][0][1] + sum + diff;
            y[i][1] = 10 + 3 * x[i][1][1] + sum - diff;
        }
        if (singletons) {
            mz[8] = true;
            x[8][0] = x[9][1] = new double[] {1, 1};
            x[8][1] = x[9][0] = null;
            y[8] = new double[] {13 + Math.sqrt(total), Double.NaN};
            y[9] = new double[] {Double.NaN, 13 - Math.sqrt(total)};
        }
        return new Data(y, x, mz);
    }

    private static void check(TwinAceModel.Fit f, double a, double c, double e) {
        assertEquals(a, f.a(), EPS);
        assertEquals(c, f.c(), EPS);
        assertEquals(e, f.e(), EPS);
        assertArrayEquals(new double[] {10, 3}, f.beta(), EPS);
    }

    @Test void recoversInteriorVariancesAndFullLikelihoodWithTwinSpecificCovariates() throws IOException {
        var data = balanced(4, 3, 2, false);
        var fit = data.fit("ACE");
        check(fit, 2, 1, 1);
        assertEquals(16 * NORMAL + 4 * Math.log(7 * 12), fit.minus2LogLikelihood(), EPS);
        assertTrue(data.fit("AE").minus2LogLikelihood() > fit.minus2LogLikelihood());
        assertTrue(data.fit("CE").minus2LogLikelihood() > fit.minus2LogLikelihood());
        var independent = data.fit("E");
        check(independent, 0, 0, 4);
        assertEquals(16 * (NORMAL + Math.log(4)), independent.minus2LogLikelihood(), EPS);
    }

    @Test void singletonLikelihoodUsesFullMarginalVarianceForEitherTwin() throws IOException {
        var fit = balanced(4, 3, 2, true).fit("ACE");
        check(fit, 2, 1, 1);
        assertEquals(18 * NORMAL + 4 * Math.log(7 * 12) + 2 * Math.log(4),
                fit.minus2LogLikelihood(), EPS);
    }

    @Test void selectsExactNestedModelBoundaries() throws IOException {
        var ae = balanced(4, 2, 1, false);
        var ce = balanced(4, 2, 2, false);
        check(ae.fit("AE"), 2, 0, 2);
        check(ce.fit("CE"), 0, 2, 2);
        var aeBoundary = ae.fit("ACE");
        var ceBoundary = ce.fit("ACE");
        check(aeBoundary, 2, 0, 2);
        check(ceBoundary, 0, 2, 2);
        assertEquals(0, aeBoundary.c());
        assertEquals(0, ceBoundary.a());
        for (String components : new String[] {"ACE", "AE", "CE", "E"})
            check(balanced(4, -1, -1, false).fit(components), 0, 0, 4);
    }

    @Test void nearEChoosesCeWhenOnlyTheCeDirectionImproves() throws IOException {
        // At E the AE score depends on -0.2 + 0.3/2, the CE score on -0.2 + 0.3.
        var data = balanced(4, -.2, .3, false);
        check(data.fit("AE"), 0, 0, 4);
        check(data.fit("CE"), 0, .05, 3.95);
        check(data.fit("ACE"), 0, .05, 3.95);
    }

    @Test void originalPairLikelihoodAndGlsEquationsAgreeAfterUnbalancing() throws IOException {
        var data = balanced(4, 3, 2, true);
        data.y[2][1] += .75;
        data.x[4][0][1] -= .3;
        data.y[9][1] -= .6;
        var f = data.fit("ACE");
        double total = f.a() + f.c() + f.e();
        double[] normal = new double[2];
        double objective = 0;
        for (int i = 0; i < data.y.length; i++) {
            double cov = f.c() + (data.mz[i] ? 1 : .5) * f.a();
            double[] residual = new double[2];
            for (int t = 0; t < 2; t++)
                if (!Double.isNaN(data.y[i][t]))
                    residual[t] = data.y[i][t] - f.beta()[0] - f.beta()[1] * data.x[i][t][1];
            boolean pair = !Double.isNaN(data.y[i][0]) && !Double.isNaN(data.y[i][1]);
            double det = pair ? total * total - cov * cov : total;
            objective += Math.log(det) + (pair ? 2 : 1) * Math.log(2 * Math.PI);
            for (int t = 0; t < 2; t++) {
                if (Double.isNaN(data.y[i][t])) continue;
                double z = pair ? (total * residual[t] - cov * residual[1 - t]) / det : residual[t] / total;
                objective += residual[t] * z;
                normal[0] += z;
                normal[1] += z * data.x[i][t][1];
            }
        }
        assertEquals(objective, f.minus2LogLikelihood(), EPS);
        assertArrayEquals(new double[2], normal, EPS);
    }

    @Test void singularContrastsRejectedOnlyInModelsThatCanCollapseThem() throws IOException {
        var data = balanced(4, 3, 2, false);
        for (int i = 0; i < 4; i++) {
            data.x[i][1] = data.x[i][0].clone();
            data.y[i][1] = data.y[i][0];
        }
        assertThrows(IOException.class, () -> data.fit("ACE"));
        assertThrows(IOException.class, () -> data.fit("AE"));
        assertTrue(data.fit("CE").e() > 0);
        assertTrue(data.fit("E").e() > 0);
    }

    @Test void rejectsUnidentifiableDesignMissingPairsAndNonfiniteObservedPredictors() {
        var data = balanced(4, 3, 2, false);
        assertThrows(IOException.class, () -> data.fit("ADE"));
        data.y[0] = new double[] {Double.NaN, Double.NaN};
        assertThrows(IOException.class, () -> data.fit("ACE"));
        var rank = balanced(4, 3, 2, false);
        for (double[][] pair : rank.x) for (double[] row : pair) row[1] = 1;
        assertThrows(IOException.class, () -> rank.fit("ACE"));
        var missing = balanced(4, 3, 2, false);
        for (int i = 4; i < 8; i++) missing.y[i][0] = Double.NaN;
        assertThrows(IOException.class, () -> missing.fit("ACE"));
        var invalid = balanced(4, 3, 2, false);
        invalid.x[3][1][0] = Double.NaN;
        assertThrows(IOException.class, () -> invalid.fit("E"));
    }
}
