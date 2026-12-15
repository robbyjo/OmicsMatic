/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.jlinalg.stats.NumpyRandomState;

class HarmonyPytorchNativeTest {
    private static double[][] coordinates(int n, int p, int batches) {
        double[][] x = new double[n][p];
        for (int i = 0; i < n; i++) for (int j = 0; j < p; j++) {
            x[i][j] = (float) (Math.sin((i+1)*(j+2)*.057) + .8*Math.cos(i*.17+j*.41)
                    + .11*((i%batches)-(batches-1)/2.0)*(j%3-1) + .25*Math.sin(.13*i+j*.61));
        }
        return x;
    }

    private static String[] batches(int n, int groups, boolean joint) {
        String[] x = new String[n];
        for (int i = 0; i < n; i++) x[i] = "B"+i%groups+(joint ? ",C"+(i/9)%2 : "");
        return x;
    }

    private static void endpoints(HarmonyPytorchNative.Result fit, double... expected) {
        double[][] z = fit.corrected();
        double[] actual = {z[0][0], z[0][1], z[z.length/2][0], z[z.length/2][1], z[z.length-1][0], z[z.length-1][1]};
        assertArrayEquals(expected, actual, 1e-5);
    }

    @Test void reproducesFullOriginalLegacyKmeansFitAndConvergence() {
        var fit = HarmonyPytorchNative.integrate(coordinates(96,5,7),batches(96,7,false),HarmonyPytorchNative.Options.defaults());
        assertEquals(3,fit.clusters());
        assertEquals(7,fit.batches());
        assertTrue(fit.converged());
        assertEquals(7,fit.harmonyIterations());
        assertEquals(8,fit.objectives().length);
        endpoints(fit,1.06938231,.886520922,-.982930243,.482798755,-1.778662324,-1.124277949);
    }

    @Test void weightedKmeansChangesRngConsumptionAndOuterIterationCount() {
        double[][] x = coordinates(74,4,3);
        for (String profile : new String[]{"legacy","weighted"}) {
            var opt = new HarmonyPytorchNative.Options(4,3,200,1e-4,1e-5,1,.3,.13,2,0,"fast",19,profile);
            var fit = HarmonyPytorchNative.integrate(x,batches(74,3,false),opt);
            if (profile.equals("weighted")) {
                assertEquals(1, fit.harmonyIterations());
                endpoints(fit,.963955402,1.059157133,-.400924951,.726107299,1.586239338,.705699742);
            } else {
                assertEquals(3, fit.harmonyIterations());
                endpoints(fit,.960316777,1.03970015,-.398771614,.743015885,1.578431368,.677856147);
            }
        }
    }

    @Test void explicitOriginalRidgeAndTauMatchOriginalRun() {
        var opt = new HarmonyPytorchNative.Options(null,10,200,1e-4,1e-5,1.5,.24,.05,1.7,4,"original",0,"legacy");
        var fit = HarmonyPytorchNative.integrate(coordinates(96,5,7),batches(96,7,false),opt);
        assertTrue(fit.converged());
        assertEquals(5,fit.harmonyIterations());
        endpoints(fit,1.072172642,.961200714,-1.019748449,.475519657,-1.783147454,-1.071471214);
    }

    @Test void upstreamTracksOuterObjectiveOnlyWhenInnerConverges() {
        var opt = new HarmonyPytorchNative.Options(3,3,2,1e-4,1e-5,1,.1,.05,2,0,"fast",0,"legacy");
        var fit = HarmonyPytorchNative.integrate(coordinates(88,6,4),batches(88,4,false),opt);
        assertArrayEquals(new int[]{2,2,2},fit.clusteringIterations());
        assertEquals(1,fit.objectives().length);
        assertFalse(fit.converged());
        endpoints(fit,.915541708,1.086234927,-.829104304,.945133209,-1.334370613,-.241287485);
    }

    @Test void jointlyEncodedBatchLevelsMatchOriginalIntersection() {
        var opt = new HarmonyPytorchNative.Options(null,10,200,1e-4,1e-5,1,.18,.26,2,0,"fast",32,"legacy");
        var fit = HarmonyPytorchNative.integrate(coordinates(75,3,6),batches(75,6,true),opt);
        assertEquals(12,fit.batches());
        endpoints(fit,.804083824,.796621203,-.538381815,.447743714,1.34139502,.486085176);
    }

    @Test void oneClusterUnpenalizedInterceptHasAnalyticCorrection() {
        double[][] x = {{1,0},{3,2},{5,4},{7,6}};
        for (String method : new String[]{"original","fast"}) {
            var opt = new HarmonyPytorchNative.Options(1,1,0,1e-4,1e-5,1,.4,1,2,0,method,0,"legacy");
            var fit = HarmonyPytorchNative.integrate(x,new String[]{"a","a","b","b"},opt);
            assertArrayEquals(new double[]{7.0/3,4.0/3},fit.corrected()[0],1e-5);
            assertArrayEquals(new double[]{17.0/3,14.0/3},fit.corrected()[3],1e-5);
            assertArrayEquals(new double[]{1,0},x[0]);
        }
    }

    @Test void boundedShuffleConsumesNumPyRandomStateInOriginalOrder() {
        var rng = new NumpyRandomState(0);
        int[] order = {0,1,2,3,4,5,6,7,8,9};
        for (int i = order.length-1; i>0; i--) {
            int j=HarmonyPytorchKmeans.numpyIndex(rng,i), tmp=order[i];order[i]=order[j];order[j]=tmp;
        }
        assertArrayEquals(new int[]{2,8,4,9,1,6,7,3,0,5},order);
    }

    @Test void rejectsZeroAutomaticClustersAndNonadvancingOriginalBlock() {
        double[][] x=coordinates(4,3,2);
        assertThrows(IllegalArgumentException.class,()->HarmonyPytorchNative.integrate(x,batches(4,2,false),HarmonyPytorchNative.Options.defaults()));
        var opt=new HarmonyPytorchNative.Options(1,1,4,1e-4,1e-5,1,.1,.05,2,0,"fast",4,"legacy");
        assertTrue(assertThrows(IllegalArgumentException.class,()->HarmonyPytorchNative.integrate(x,batches(4,2,false),opt)).getMessage().contains("block"));
    }
}
