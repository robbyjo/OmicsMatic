/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.List;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class GeneticConditionalTest {
    private static final int[][] PAIRS = {{0,0},{0,1},{0,2},{1,1},{1,2},{2,2}};
    private static final List<String> STATISTICS = List.of("slope", "beta", "beta_fixed_scale",
            "residual_rg", "partial_rg", "rg", "rg_difference", "beta_difference");

    private static double[][] covariance() {
        return new double[][]{{.64, .22, .12}, {.22, .49, -.07}, {.12, -.07, .36}};
    }

    // Positive diagonal plus a shared error component, with unequal variances and both covariance signs.
    private static double[][] sampling() {
        double[][] v = new double[6][6];
        double[] u = {.013, -.010, .009, .008, -.012, -.011};
        for (int i = 0; i < 6; i++) {
            for (int j = 0; j < 6; j++) v[i][j] = u[i] * u[j];
            v[i][i] += .0002 + i * .00003;
        }
        return v;
    }

    private static GeneticConditional.Estimate find(List<GeneticConditional.Estimate> rows, String statistic,
                                                     int i, int j, int k) {
        var selected = rows.stream().filter(r -> r.statistic().equals(statistic)
                && r.trait() == i && r.other() == j && r.target() == k).toList();
        assertEquals(1, selected.size(), statistic);
        return selected.get(0);
    }

    // Project on the original scale first. All formulae here operate on the three raw traits.
    private static double estimate(String name, double[][] s) {
        double a = s[0][0], b = s[1][1], c = s[2][2];
        double d = s[0][1], x = s[0][2], y = s[1][2];
        double vx = a - d*d/b, vy = c - y*y/b, cross = x - d*y/b;
        double first = cross / vx;
        double second = (y - d*x/a) / (b - d*d/a);
        return switch (name) {
            case "slope" -> first;
            case "beta", "beta_fixed_scale" -> first * Math.sqrt(a/c);
            case "rg" -> x / Math.sqrt(a*c);
            case "rg_difference" -> x / Math.sqrt(a*c) - y / Math.sqrt(b*c);
            case "beta_difference" -> first * Math.sqrt(a/c) - second * Math.sqrt(b/c);
            case "residual_rg" -> cross / Math.sqrt(vx*c);
            case "partial_rg" -> cross / Math.sqrt(vx*vy);
            default -> throw new AssertionError(name);
        };
    }

    private static double referenceSe(String name, double[][] v) {
        double h = 1e-6;
        double[] gradient = new double[PAIRS.length];
        boolean fixed = name.equals("beta_fixed_scale");
        double[][] s = covariance();
        for (int d = 0; d < PAIRS.length; d++) {
            int i = PAIRS[d][0], j = PAIRS[d][1];
            double[][] lo = covariance(), hi = covariance();
            lo[i][j] = lo[j][i] = s[i][j] - h;
            hi[i][j] = hi[j][i] = s[i][j] + h;
            String varying = fixed ? "slope" : name;
            gradient[d] = (estimate(varying,hi) - estimate(varying,lo)) / (2*h);
            if (fixed) gradient[d] *= Math.sqrt(s[0][0]/s[2][2]);
        }
        double variance = 0;
        for (int i = 0; i < gradient.length; i++)
            for (int j = 0; j < gradient.length; j++)
                variance += gradient[i] * v[i][j] * gradient[j];
        return Math.sqrt(variance);
    }

    @Test void deltaMethodIncludesAllCovariancesAndDependentDifferences() {
        double[][] s = covariance(), v = sampling();
        var fit = GeneticConditional.fit(s,v,0,1);
        for (String name : STATISTICS) {
            var row = find(fit,name,0,1,2);
            double expected = estimate(name,covariance());
            double se = referenceSe(name,sampling());
            assertEquals(expected,row.estimate(),1e-12,name);
            assertEquals(se,row.se(),1e-10,name);
            assertEquals(expected/se,row.z(),1e-7,name);
            assertTrue(row.p() >= 0 && row.p() <= 1,name);
            assertEquals(expected - 1.959963984540054*se,row.lower(),1e-8,name);
            assertEquals(expected + 1.959963984540054*se,row.upper(),1e-8,name);
        }
        assertNotEquals(find(fit,"beta",0,1,2).se(),find(fit,"beta_fixed_scale",0,1,2).se(),1e-6);
        for (int i = 0; i < s.length; i++) assertArrayEquals(covariance()[i],s[i]);
        for (int i = 0; i < v.length; i++) assertArrayEquals(sampling()[i],v[i]);
    }

    @Test void noSamplingMatrixKeepsPointEstimatesAndWithholdsInference() {
        var rows = GeneticConditional.fit(covariance(),null,0,1);
        for (String name : STATISTICS) {
            var row = find(rows,name,0,1,2);
            assertEquals(estimate(name,covariance()),row.estimate(),1e-12,name);
            for (double x : new double[]{row.se(),row.z(),row.p(),row.lower(),row.upper()})
                assertTrue(Double.isNaN(x),name);
        }
    }

    @Test void changingTraitUnitsAlsoRescalesSamplingCovariance() {
        double[][] s = covariance(), v = sampling();
        double[] scale = {.85,1.2,.5};
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) s[i][j] *= scale[i]*scale[j];
        for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++)
                v[i][j] *= scale[PAIRS[i][0]] * scale[PAIRS[i][1]] * scale[PAIRS[j][0]] * scale[PAIRS[j][1]];
        var original = GeneticConditional.fit(covariance(),sampling(),0,1);
        var scaled = GeneticConditional.fit(s,v,0,1);
        for (String name : STATISTICS) {
            var a = find(original,name,0,1,2);
            var b = find(scaled,name,0,1,2);
            double factor = name.equals("slope") ? scale[2]/scale[0] : 1;
            assertEquals(a.estimate()*factor,b.estimate(),1e-12,name);
            assertEquals(a.se()*factor,b.se(),1e-12,name);
        }
    }

    @Test void permutingTraitsAndAddingATargetRequiresReindexingThePackedCovariance() {
        // New order: original target, unrelated extra target, second predictor, first predictor.
        int[] index = {3,2,0};
        int[] pair = {9,8,3,7,2,0};
        double[][] s = new double[4][4], v = new double[10][10];
        s[1][1] = .46;
        s[1][0] = s[0][1] = .04;
        s[1][2] = s[2][1] = .07;
        s[1][3] = s[3][1] = -.02;
        for (int i = 0; i < 10; i++) v[i][i] = .001;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++) s[index[i]][index[j]] = covariance()[i][j];
        for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++) v[pair[i]][pair[j]] = sampling()[i][j];
        var fit = GeneticConditional.fit(s,v,3,2);
        for (String name : STATISTICS) {
            var row = find(fit,name,3,2,0);
            assertEquals(estimate(name,covariance()),row.estimate(),1e-12,name);
            assertEquals(referenceSe(name,sampling()),row.se(),1e-10,name);
        }
        assertEquals(-.02/Math.sqrt(.46*.64),find(fit,"rg",3,2,1).estimate(),1e-12);
    }

    @Test void singularSamplingCovarianceCanStillYieldValidUncertainty() {
        double[][] v = new double[6][6];
        v[2][2] = .0004;
        v[4][4] = .0009;
        v[2][4] = v[4][2] = -.0001;
        var fit = GeneticConditional.fit(covariance(),v,0,1);
        assertEquals(referenceSe("beta_difference",v),find(fit,"beta_difference",0,1,2).se(),1e-10);
    }

    @Test void rejectsInvalidOrUnidentifiedModels() {
        double[][] indefinite = {{1,.9,.9},{.9,1,-.9},{.9,-.9,1}};
        double[][] zero = {{0,0,0},{0,.7,.2},{0,.2,.5}};
        double[][] collinear = {{1,1,.3},{1,1,.3},{.3,.3,1}};
        for (double[][] invalid : List.of(indefinite,zero,collinear))
            assertThrows(IllegalArgumentException.class,()->GeneticConditional.fit(invalid,null,0,1));
        assertThrows(IllegalArgumentException.class,()->GeneticConditional.fit(covariance(),null,1,1));
        assertThrows(IllegalArgumentException.class,()->GeneticConditional.fit(covariance(),new double[5][5],0,1));
        double[][] v = sampling();
        v[0][1] = v[1][0] = 1;
        assertThrows(IllegalArgumentException.class,()->GeneticConditional.fit(covariance(),v,0,1));
    }

    @Test void commonScaleDoesNotCreateSpuriousSignificance() {
        double[][] s = {{1,.9},{.9,1}};
        double[][] v = {{.01,.009,.01},{.009,.0081,.009},{.01,.009,.01}};
        var row = find(GeneticConditional.fit(s,v,0,1),"predictor_rg",0,1,-1);
        assertEquals(.9,row.estimate(),1e-15);
        assertEquals(0,row.se());
        assertTrue(Double.isNaN(row.z()));
        assertTrue(Double.isNaN(row.p()));
        assertTrue(Double.isNaN(row.lower()));
        assertTrue(Double.isNaN(row.upper()));
    }
}
