/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class ModelBootstrapTest {
    private static final double EPS = 1e-12;
    private final double[] y = {2,8,3,7,4,1,9};
    private final double[] a = {6,4,2,4,1,5,6};
    private final double[] b = {2,8,2,3,4,2,5};

    // R 4.6.1, boot 1.3-32, Mersenne-Twister/Inversion/Rejection.
    // set.seed(473); boot(data.frame(y,a,b), function(d,i) {
    //   x <- cor(d$y[i],d$a[i]); z <- cor(d$y[i],d$b[i])
    //   if (!is.finite(x+z)) return(rep(NA_real_,6))
    //   c(x,x^2,z,z^2,x-z,x^2-z^2)
    // }, R=6)
    @Test void pairedColumnMajorDrawsMatchOrdinaryBoot() {
        var r = ModelBootstrap.compute(y,a,b,6,473);
        assertEquals(0,r.invalid());
        assertArrayEquals(new double[]{0.13895016790748435,0.019307149161518093,0.762027696230163,
                0.5806862098218495,-0.6230775283226786,-0.5613790606603314},r.observed(),EPS);
        double[][] expected = {
                {0.4178239091892194,0.8378148373342755}, {0.31530854537076686,0.755049678860231},
                {-0.10317557530475348,0.7785145900470232}, {-0.35037429748427024,0.7971928005923018},
                {-0.4370786380607689,0.6818540988326046}, {0.09721779442925368,0.9465222854534742}};
        assertEquals(expected.length,r.replicates().length);
        for (int i=0; i<expected.length; i++) {
            double x=expected[i][0], z=expected[i][1];
            assertArrayEquals(new double[]{x,x*x,z,z*z,x-z,x*x-z*z},r.replicates()[i],EPS);
        }
    }

    @Test void pairedIntervalsMatchBootCiAfterJointExclusions() {
        var r=ModelBootstrap.compute(y,a,b,499,473);
        assertEquals(2,r.invalid());
        double[][] expected = {
                {-0.8712368458915459,0.9522268597327419}, {0.00038977513355454988,0.9263242801902373},
                {0.49266187181906684,0.9894627612591047}, {0.24273201334124977,0.9790376926248844},
                {-1.6752007327473215,0.3438245117034241}, {-0.8949592400725103,0.5254032914407119}};
        for (int col=0; col<6; col++) {
            int index=col;
            double[] v=Arrays.stream(r.replicates()).mapToDouble(row -> row[index]).toArray();
            assertArrayEquals(expected[col],ModelBootstrap.percentile(v,0.95),EPS);
        }
    }

    @Test void optionalSecondPredictorAndSeedZero() {
        var r=ModelBootstrap.compute(y,a,null,7,0);
        assertEquals(2,r.observed().length);
        assertEquals(0,r.invalid());
        double[] expected = {0.19899748742132398,0.30504885174892393,0.05149286505444372,
                0.3998742831002535,-0.4013508119174597,-0.36232865092627053,0.0045043217177856386};
        for (int i=0;i<expected.length;i++) {
            double x=expected[i];
            assertArrayEquals(new double[]{x,x*x},r.replicates()[i],EPS);
        }
    }

    @Test void invalidInEitherModelInvalidatesWholeReplicate() {
        var r=ModelBootstrap.compute(new double[]{1,1,4,4}, new double[]{1,3,1,4},
                new double[]{4,4,4,1},16,-3);
        assertEquals(8,r.invalid());
        for (int i=0;i<16;i++) {
            boolean invalid = switch (i+1) {
                case 1,3,4,8,10,11,14,15 -> true;
                default -> false;
            };
            for (double v : r.replicates()[i]) assertEquals(invalid,Double.isNaN(v));
        }
    }

    @Test void indexSamplingCrossesSixteenBitBoundary() {
        double[] x=new double[32769], z=new double[x.length];
        for (int i=0;i<x.length;i++) {
            x[i]=i+1;
            z[i]=(i+1)%51;
        }
        var r=ModelBootstrap.compute(x,z,null,2,35);
        assertEquals(-0.00055160217134383408,r.replicates()[0][0],EPS);
        assertEquals(-0.00207042079413857077,r.replicates()[1][0],EPS);
    }

    @Test void materializedRowIndicesMatchROrdinaryArray() {
        int[][] expected = {
                {6,4,4,1,1,4,5}, {1,2,4,1,6,3,0}, {5,2,1,5,3,4,2},
                {1,5,6,1,5,3,0}, {0,4,3,5,3,5,5}, {5,0,6,6,0,3,5}};
        assertArrayEquals(expected, ModelBootstrap.resample(7,6,473));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.resample(0,1,0));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.resample(3,0,0));
    }

    @Test void fixedAndRefittedResidualsShareOrdinaryDraws() {
        double[] z = {1,3,4,5,2,7,8};
        var r = ModelBootstrap.residual(y,a,z,6,473);
        // Direct centered cross-products on the six row sets above. The first
        // contrast holds the full-sample slope 77/276 fixed throughout.
        assertArrayEquals(new double[]{-0.10855806473121418,-0.018383469226041043},r.observed(),EPS);
        double[][] expected = {
                {0.11159997690822437,0.2820011417270025}, {-0.2160281113356886,-0.08324652606131816},
                {0.22513248368347327,0.4040514148073652}, {0.09390015794527107,-0.00460758453085823},
                {0.09955415290561881,-0.0504045119758742}, {-0.3604770306262722,0.02837321075812893}};
        assertEquals(0,r.invalid());
        assertEquals(expected.length,r.replicates().length);
        for (int i=0; i<expected.length; i++) assertArrayEquals(expected[i],r.replicates()[i],EPS);
        assertArrayEquals(new double[]{1,3,4,5,2,7,8},z);
    }

    @Test void pairedResidualDrawsExcludePerfectFitsAndRankLoss() {
        var r = ModelBootstrap.residual(new double[]{1,2,4},new double[]{4,5,1},new double[]{1,4,8},64,3);
        int[][] rows = ModelBootstrap.resample(3,64,3);
        int invalid = 0;
        for (int i=0; i<rows.length; i++) {
            if (Arrays.stream(rows[i]).distinct().count() < 3) {
                assertArrayEquals(new double[]{Double.NaN,Double.NaN},r.replicates()[i]);
                invalid++;
            } else assertArrayEquals(r.observed(),r.replicates()[i],EPS);
        }
        assertTrue(invalid > 0 && invalid < rows.length);
        assertEquals(invalid,r.invalid());
    }

    @Test void residualRejectsBadSeriesAndUnidentifiedObservedContrasts() {
        double[] flat = new double[y.length];
        double[] affine = Arrays.stream(a).map(v -> 7*v+2).toArray();
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.residual(y,a,affine,6,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.residual(y,a,flat,6,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.residual(flat,a,b,6,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.residual(y,flat,b,6,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.residual(y,a,null,6,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.residual(y,a,new double[5],6,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.residual(y,a,b,0,1));
        double[] bad = b.clone();
        bad[2] = Double.NaN;
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.residual(y,a,bad,6,1));
    }

    @Test void referenceRankInterpolationAndFiniteFiltering() {
        double[] v = {31,1,Double.NaN,0,Double.NEGATIVE_INFINITY,45,6,-2,5,30,Double.POSITIVE_INFINITY,19,10};
        double[] original = v.clone();
        assertArrayEquals(new double[]{-1.1337250979643891,38.936075685750723},
                ModelBootstrap.percentile(v,0.75),EPS);
        assertArrayEquals(original,v);
        assertArrayEquals(new double[]{2,6},ModelBootstrap.percentile(new double[]{1,2,3,4,5,6,7},0.5));
    }

    @Test void extremeRanksAndNoFiniteDraws() {
        assertArrayEquals(new double[]{-1,8},ModelBootstrap.percentile(new double[]{8,-1,3},0.99));
        assertArrayEquals(new double[]{9,9},ModelBootstrap.percentile(new double[]{Double.NaN,9},0.95));
        assertArrayEquals(new double[]{Double.NaN,Double.NaN},
                ModelBootstrap.percentile(new double[]{Double.NaN,Double.NEGATIVE_INFINITY},0.95));
    }

    @Test void rejectsInvalidConfidence() {
        for (double c : new double[]{Double.NaN,0,-1,1,1.1,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.percentile(a,c));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.percentile(null,0.95));
    }

    @Test void rejectsInvalidInputs() {
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(y,a,b,0,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(y,a,b,2,Integer.MIN_VALUE));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(null,a,b,2,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(y,null,b,2,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(y,a,new double[6],2,1));
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(y,new double[3],b,2,1));
        var tiny = new double[]{2,3};
        assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(tiny,tiny,null,2,1));
    }

    @Test void rejectsConstantAndNonFiniteSeries() {
        for (double v : new double[]{0,Double.NaN,Double.POSITIVE_INFINITY}) {
            double[] bad=new double[y.length];
            bad[1]=v;
            assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(bad,a,b,20,1));
            assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(y,bad,b,20,1));
            assertThrows(IllegalArgumentException.class, () -> ModelBootstrap.compute(y,a,bad,20,1));
        }
    }

    @Test void handlesExtremeFiniteScalesWithoutChangingInputs() {
        double[] big = {1e308, 0, -1e308}, small = {-Double.MIN_VALUE, 0, Double.MIN_VALUE};
        var result=ModelBootstrap.compute(big,small,big,50,1);
        assertArrayEquals(new double[]{-1,1,1,1,-2,0},result.observed(),EPS);
        assertArrayEquals(new double[]{1e308,0,-1e308},big);
        assertArrayEquals(new double[]{-Double.MIN_VALUE,0,Double.MIN_VALUE},small);
    }
}
