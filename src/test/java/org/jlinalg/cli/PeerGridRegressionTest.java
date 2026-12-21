/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.function.IntToDoubleFunction;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class PeerGridRegressionTest {
    private static final double[][] NONE = new double[0][];
    private static final int[][] FIRST = {{0,0}};
    private static final int[] ZERO = {0};

    private static double[] row(IntToDoubleFunction f) {
        return IntStream.range(0,17).mapToDouble(f).toArray();
    }

    private static double[][] expression() {
        return new double[][]{row(i -> (5*i+2)%11), row(i -> (i*i+3*i+8)%17 + i%3*0.25)};
    }

    private static double[][] dosages() {
        return new double[][]{row(i -> (i*i+3*i)%7/3.0), row(i -> i%3)};
    }

    private static double[][] covariates() {
        return new double[][]{row(i -> i%2)};
    }

    private static double[][] factors() {
        return new double[][]{row(i -> (i*3)%13),row(i -> i-8),row(i -> (i*i+2)%11)};
    }

    private record Fit(int k, int index, int df, double beta, double se, double p, String status) {}

    private static List<Fit> fits(double[][] y, double[][] x, double[][] c, double[][] z,
                                  int[] grid, int[][] pairs) throws IOException {
        List<Fit> results = new ArrayList<>();
        PeerGridRegression.scan(y,x,c,z,grid,pairs,
                (k,i,df,b,se,p,status) -> results.add(new Fit(k,i,df,b,se,p,status)));
        return results;
    }

    @Test void agreesWithRAcrossSkippedFactorCountsAndTiedValues() throws Exception {
        // In each model, coef(summary(lm(response ~ covariates + factorPrefix + dosage)))
        // gives the dosage estimate, standard error and two-sided t probability below.
        double[][] expected = {
            {0.43689788053949952,1.38435633374961897,0.75696437002699801},
            {0.68678160919540299,1.11607896083624247,0.54819533282818700},
            {2.15028901734104005,1.05663185919147651,0.06123732389498099},
            {-0.13793103448275801,0.97856536339277067,0.88991565328062860},
            {0.30896976929196651,1.32723235408012163,0.81954755898995657},
            {0.77448657187993752,1.06053535112094655,0.47817443873661902},
            {2.17205467563462840,1.09464617885981630,0.06874976629965104},
            {-0.14691943127962068,1.01573313402374299,0.88721056721479752},
            {0.40031166035095744,1.37757031700122656,0.77676843596743994},
            {0.60444187561139628,1.12126498243001693,0.60057781824520895},
            {2.27774214326678015,0.96331580368067571,0.03751581315708073},
            {-0.47747470737358877,0.96113327999104048,0.62912075377440901}
        };
        int[] grid = {0,1,3};
        int[][] pairs = {{1,0},{1,1},{0,0},{0,1}};
        double[][] y = expression(), x = dosages(), c = covariates(), z = factors();
        var actual = fits(y,x,c,z,grid,pairs);
        assertEquals(expected.length, actual.size());
        for (int i=0; i<actual.size(); i++) {
            Fit f = actual.get(i);
            assertEquals("OK", f.status());
            assertEquals(grid[i/4], f.k());
            assertEquals(i%4, f.index());
            assertEquals(14 - f.k(), f.df());
            assertArrayEquals(expected[i], new double[]{f.beta(),f.se(),f.p()}, 2e-12);
        }
        // Prefix results are identical even when the intervening counts are not requested.
        assertEquals(actual.subList(8,12),fits(y,x,c,z,new int[]{3},pairs));
        assertArrayEquals(expression(),y);
        assertArrayEquals(dosages(),x);
        assertArrayEquals(covariates(),c);
        assertArrayEquals(factors(),z);
    }

    @Test void handlesInterceptOnlyAndExtremeScales() throws Exception {
        for (int shift : new int[]{-800,0,800}) {
            double[][] y = expression(), x = dosages();
            for (int i=0; i<17; i++) {
                y[0][i] = Math.scalb(y[0][i],shift);
                x[0][i] = Math.scalb(x[0][i],shift-2);
            }
            Fit f = fits(y,x,NONE,NONE,ZERO,FIRST).get(0);
            assertEquals("OK",f.status());
            assertEquals(15,f.df());
            assertEquals(4*1.9588550983899824,f.beta(),1e-12);
            assertEquals(4*1.0982206928447324,f.se(),1e-12);
            assertEquals(0.094718719658264533,f.p(),1e-12);
        }
    }

    @Test void rejectsConfoundedSharedDesignBeforeAnyResults() {
        double[][] z = {row(i -> i),row(i -> 2*i+1e-9*(i%2))};
        assertThrows(IOException.class, () -> PeerGridRegression.scan(expression(),dosages(),
                NONE,z,new int[]{0,1,2},FIRST,
                (k,i,df,b,se,p,s) -> fail("Partial association emitted")));
        for (double v : new double[]{2, Double.NaN, Double.POSITIVE_INFINITY})
            assertThrows(IOException.class, () -> fits(expression(),dosages(),
                    new double[][]{row(i -> v)},NONE,ZERO,FIRST));
    }

    @Test void diagnosesPairsIndividuallyAndAtTheAffectedPrefix() throws Exception {
        double[][] y = {row(i -> 2),row(i -> 2 + i%3),row(i -> i%2),expression()[0],
                        row(i -> i == 3 ? Double.NaN : 1)};
        double[][] x = {row(i -> 0),row(i -> i%3),row(i -> i%2),
                        row(i -> i == 5 ? Double.POSITIVE_INFINITY : 2)};
        int[][] pairs = {{0,1},{1,0},{1,1},{2,1},{3,2},{3,1},{4,1},{3,3}};
        var actual = fits(y,x,NONE,covariates(),new int[]{0,1},pairs);
        assertEquals("CONSTANT_EXPRESSION",actual.get(0).status());
        assertEquals("CONSTANT_DOSAGE",actual.get(1).status());
        assertEquals("EXACT_FIT",actual.get(2).status());
        assertEquals(1,actual.get(2).beta(),1e-12);
        assertEquals("OK",actual.get(3).status());
        assertEquals("OK",actual.get(4).status());
        assertEquals("ALIASED_EXPRESSION",actual.get(11).status());
        assertEquals("ALIASED_DOSAGE",actual.get(12).status());
        assertEquals("OK",actual.get(13).status());
        assertEquals("NONFINITE_EXPRESSION",actual.get(14).status());
        assertEquals("NONFINITE_DOSAGE",actual.get(15).status());
        for (var f : actual) assertEquals(f.status().equals("OK"),Double.isFinite(f.p()));
    }

    @Test void distinguishesVeryStrongEffectsFromExactFits() throws Exception {
        double[][] y = {row(i -> i%3 + 1e-9*(i%2))};
        var f = fits(y,new double[][]{row(i -> i%3)},NONE,NONE,ZERO,FIRST).get(0);
        assertEquals("OK", f.status());
        assertTrue(f.se() > 0 && f.se() < 1e-9);
        assertTrue(f.p() > 0 && f.p() < 1e-100);
    }

    @Test void distinguishesUnderflowFromExactFitAndUnavailableEstimates() throws Exception {
        double[] x = IntStream.range(0, 2048).mapToDouble(i -> i%3).toArray();
        double[] y = IntStream.range(0, 2048).mapToDouble(i -> i%3 + 0.01*(i%2)).toArray();
        var f = fits(new double[][]{y},new double[][]{x},NONE,NONE,ZERO,FIRST).get(0);
        assertEquals("P_UNDERFLOW",f.status());
        assertEquals(0.0,f.p());
        assertTrue(Double.isFinite(f.beta()) && f.se() > 0);
    }

    @Test void rejectsWrongDimensionsOrderAndDegreesOfFreedom() {
        for (int[] grid : new int[][]{{},{-1},{2,1},{1,1},{4}})
            assertThrows(IOException.class, () -> fits(expression(),dosages(),NONE,factors(),grid,FIRST));
        assertThrows(IOException.class, () -> fits(expression(),dosages(),NONE,NONE,ZERO,new int[][]{{1,2}}));
        assertThrows(IOException.class, () -> fits(expression(),new double[][]{{0,1,2}},NONE,NONE,ZERO,FIRST));
        assertThrows(IOException.class, () -> fits(new double[][]{{1,2,3}},
                new double[][]{{0,1,2}},new double[][]{{1,0,0}},NONE,ZERO,FIRST));
        assertThrows(IOException.class, () -> PeerGridRegression.scan(expression(),dosages(),
                NONE,NONE,ZERO,FIRST,(k,i,df,b,se,p,s) -> {throw new IOException("Write failed");}));
    }
}
