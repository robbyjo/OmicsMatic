/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ApeNativeTest {
    @TempDir Path dir;
    private static final double[][] WEIGHTS = {{0,1,2,0,0},{0,0,1,0,0},{2,0,0,1,0},{0,0,0,0,0},{1,0,0,0,0}};
    private static final double[][] DISTANCE = {{0,1,2,6},{1,0,1,2},{2,1,0,1},{6,2,1,0}};

    @Test void bothCorrectionsReconstructAdjustedDistances() {
        for (String method : new String[]{"lingoes","cailliez"}) {
            var fit = ApePcoa.calculate(DISTANCE, method);
            assertEquals(method.equals("lingoes") ? 6.75 : 4.20809924354783, fit.constant(), 1e-11);
            var points = fit.corrected().vectors();
            for (int i = 0; i < points.length; i++) for (int j = 0; j < i; j++) {
                double d = DISTANCE[i][j], c = fit.constant();
                double expected = method.equals("lingoes") ? Math.sqrt(d*d + 2*c) : d+c;
                assertEquals(expected, distance(points[i], points[j]), 1e-11);
            }
        }
    }

    @Test void negativeSpectrumIncludesZeroAndSignedFractions() {
        var fit = ApePcoa.calculate(DISTANCE, "none");
        assertEquals(11.75, fit.raw().trace(), 1e-14);
        assertEquals(2, fit.raw().positive());
        assertArrayEquals(new double[]{18.12764045228235,.372359547717654,0,-6.75},fit.values()[0],1e-12);
        assertArrayEquals(new double[]{.777426264133825,.222573735866176,0,0},fit.values()[2],1e-12);
        assertArrayEquals(new double[]{.75,.25,0,0},fit.values()[3],1e-14);
    }

    @Test void repeatedAxesAreCheckedByTheirJointGeometry() {
        double[][] d = {{0,1,1,1},{1,0,1,1},{1,1,0,1},{1,1,1,0}};
        var fit = ApePcoa.calculate(d, "cailliez");
        assertNull(fit.corrected());
        assertArrayEquals(new double[]{.5,.5,.5}, fit.values()[0], 1e-14);
        for (int i = 0; i < 4; i++) for (int j = 0; j < i; j++)
            assertEquals(1, distance(fit.raw().vectors()[i],fit.raw().vectors()[j]),1e-13);
        assertThrows(IllegalArgumentException.class, () -> ApePcoa.calculate(new double[4][4], "none"));
    }

    private static double distance(double[] a, double[] b) {
        double squared = 0;
        for (int j = 0; j < a.length; j++) squared += (a[j]-b[j])*(a[j]-b[j]);
        return Math.sqrt(squared);
    }

    @Test void asymmetricWeightsAndIsolatedSiteRetainApeScalingAndAlternatives() {
        double[] y = {1,1,2,4,8};
        var result = ApeMoran.calculate(y,WEIGHTS,false,false,"two.sided",new ArrayList<>());
        assertEquals(-.1115900383141762, result.observed(), 1e-15);
        assertEquals(.3083539983719593, result.sd(), 1e-14);
        assertEquals(.6535275384599712, result.probability(), 1e-14);
        var upper = ApeMoran.calculate(y,WEIGHTS,false,true,"greater",new ArrayList<>());
        assertEquals(-.0902737117153269, upper.observed(), 1e-14);
        assertEquals(.6044607195343499/2, upper.probability(), 1e-14);
    }

    @Test void omissionRecomputesRowsButRetainsOriginalExpectedValue() {
        double[] y = {1,Double.NaN,2,4,8};
        var warnings = new ArrayList<String>();
        var no = ApeMoran.calculate(y,WEIGHTS,false,false,"two.sided",warnings);
        assertArrayEquals(new String[]{"NA","-0.25","NA","NA"}, no.fields());
        var yes = ApeMoran.calculate(y,WEIGHTS,true,true,"two.sided",warnings);
        assertEquals(-.25,yes.expected());
        assertEquals(-.132789238548105,yes.observed(),1e-14);
        assertEquals(.783655975752924,yes.probability(),1e-14);
        assertFalse(warnings.isEmpty());
    }

    @Test void twoSidedUndefinedAndOneSidedNanMatchDistinctOriginalOutcomes() {
        double[] y = {1,2,3,4,5};
        double[][] w = new double[5][5];
        assertThrows(IllegalArgumentException.class, () -> ApeMoran.calculate(y,w,false,false,"two.sided",new ArrayList<>()));
        var result = ApeMoran.calculate(y,w,false,false,"less",new ArrayList<>());
        assertTrue(Double.isNaN(result.probability()));
    }

    @Test void namedMatricesRejectMisorderedIdsWithoutPublishingPartialResults() throws Exception {
        Path file = Files.writeString(dir.resolve("bad.tsv"), "id\tx\ty\ny\t0\t1\nx\t1\t0\n");
        Path output = dir.resolve("result");
        String[] command = {"pcoa","--distance",file.toString(),"--out",output.toString()};
        assertEquals(2,ApeNative.run(command,System.out,System.err));
        assertFalse(Files.exists(output));
        Files.writeString(file,"id\tx\ty\nx\t0\t1\ny\t1\t0\n");
        assertEquals(0,ApeNative.run(command,System.out,System.err));
        assertEquals("id\tAxis.1",Files.readAllLines(output.resolve("vectors.tsv")).get(0));
        assertEquals(2,ApeNative.run(command,System.out,System.err));
    }
}
