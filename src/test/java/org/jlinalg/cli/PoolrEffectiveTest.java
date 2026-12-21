/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.jlinalg.cli.PoolrEffective.estimate;
import static org.jlinalg.cli.PoolrEffective.spectrum;
import static org.junit.jupiter.api.Assertions.*;

final class PoolrEffectiveTest {
    private final List<String> warnings = new ArrayList<>();

    private static void check(PoolrEffective.Estimate est, String method, double raw, int count, Double c) {
        assertEquals(method, est.method());
        assertEquals(raw, est.raw(), 1e-13);
        assertEquals(count, est.count(), 0);
        assertEquals(c, est.parameter());
    }

    @Test void blockSpectrumAndAllFiveDefaultEstimates() throws IOException {
        double[][] r = {{1,-.75,0},{-.75,1,0},{0,0,1}};
        var values = spectrum(r);
        assertArrayEquals(new double[]{1.75,1,.25}, values, 1e-14);
        assertArrayEquals(new double[]{-.75,1,0}, r[1], 0);
        // Sample variance of the eigenvalues is .5625, so Nyholt gives 2.625.
        check(estimate("nyholt",values,r,null,warnings), "nyholt",2.625,2,null);
        check(estimate("liji",values,r,null,warnings), "liji",3+3*Math.scalb(1.0,-26),3,null);
        check(estimate("gao",values,r,null,warnings), "gao",3,3,.995);
        check(estimate("galwey",values,r,null,warnings), "galwey",Math.pow(1.5+Math.sqrt(1.75),2)/3,2,null);
        check(estimate("chen",null,r,null,warnings), "chen",1+2/(1+Math.pow(.75,7)),2,7.0);
        assertTrue(warnings.isEmpty());
    }

    @Test void indefiniteMatrixRetainsNegativeSpectrumAndDoesNotCapLiJiAtDimension() throws IOException {
        double[][] r = {{1,.75,.75},{.75,1,-.75},{.75,-.75,1}};
        double[] values = spectrum(r);
        assertArrayEquals(new double[]{1.75,1.75,-.5}, values, 1e-13);
        check(estimate("nyholt",values,r,null,warnings), "nyholt",1.875,1,null);
        check(estimate("liji",values,r,null,warnings), "liji",4+3*Math.scalb(1.0,-26),4,null);
        check(estimate("gao",values,r,null,warnings), "gao",2,2,.995);
        assertEquals(2, estimate("galwey",values,r,null,warnings).raw(), 1e-13);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Galwey") && s.contains("negative")));
        assertEquals(-.5, values[2], 1e-13);
    }

    @Test void galweyTruncatesOnlyNegativeComponentsWithoutChangingInput() throws IOException {
        double[] values = {-2,4,0,1};
        check(estimate("galwey",values,null,null,warnings), "galwey",1.8,1,null);
        assertArrayEquals(new double[]{-2,4,0,1}, values, 0);
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("negative"));
    }

    @Test void liJiShiftsMagnitudesBeforeSeparatingIntegerAndFractionalParts() throws IOException {
        // The offset moves the magnitude across 2, removing one whole unit from the sum.
        double halfEps = Math.scalb(1.0,-27);
        double[] values = {-2+halfEps,.5};
        check(estimate("liji",values,null,null,warnings), "liji",1.5+3*halfEps,1,null);
    }

    @Test void gaoUsesStrictlyGreaterThanEvenOnItsDefaultBoundary() throws IOException {
        double[] values = {1,199};
        check(estimate("gao",values,null,null,warnings), "gao",2,2,.995);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("boundary")));
        double below = Math.nextDown(.995);
        check(estimate("gao",values,null,below,warnings), "gao",1,1,below);
        assertArrayEquals(new double[]{1,199}, values, 0);
    }

    @Test void gaoSortsDescendingAndHandlesZeroAndRepeatedEigenvalues() throws IOException {
        double[] values = {.5,1,.5,2};
        check(estimate("gao",values,null,0.0,warnings), "gao",1,1,0.0);
        check(estimate("gao",values,null,.75,warnings), "gao",3,3,.75);
        assertArrayEquals(new double[]{.5,1,.5,2}, values, 0);
    }

    @Test void chenUsesAbsoluteRowEntriesAndCustomPower() throws IOException {
        double[][] r = {{1,-.5,0},{-.5,1,.25},{0,.25,1}};
        check(estimate("chen",null,r,1.0,warnings), "chen",2.0/3+4.0/7+4.0/5,2,1.0);
        check(estimate("chen",null,r,2.0,warnings), "chen",4.0/5+16.0/21+16.0/17,2,2.0);
        assertTrue(warnings.isEmpty());
    }

    @Test void nearIntegerEstimateWarnsButStillRoundsDown() throws IOException {
        var est = estimate("nyholt",new double[]{1+1e-6,1-1e-6},null,null,warnings);
        check(est, "nyholt",2-1e-12,1,null);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("integer")));
    }

    @ParameterizedTest
    @ValueSource(doubles={-.1, 1, Double.POSITIVE_INFINITY, Double.NaN})
    void rejectsInvalidGaoCutoffs(double c) {
        assertThrows(IOException.class, () -> estimate("gao",new double[]{1,1},null,c,warnings));
    }

    @ParameterizedTest
    @ValueSource(doubles={0, .999, Double.POSITIVE_INFINITY, Double.NaN})
    void rejectsInvalidChenPowers(double power) {
        assertThrows(IOException.class, () -> estimate("chen",null,new double[][]{{1,0},{0,1}},power,warnings));
    }

    @Test void rejectsIncompleteOrUndefinedComputations() {
        double[] values = {0,-1};
        assertThrows(IOException.class, () -> estimate("chen",values,null,null,warnings));
        assertThrows(IOException.class, () -> estimate("nyholt",null,null,null,warnings));
        assertThrows(IOException.class, () -> estimate("nyholt",new double[]{1},null,null,warnings));
        assertThrows(IOException.class, () -> estimate("nyholt",new double[]{1,Double.NaN},null,null,warnings));
        assertThrows(IOException.class, () -> estimate("galwey",values,null,null,warnings));
        assertThrows(IOException.class, () -> estimate("gao",values,null,null,warnings));
        assertThrows(IOException.class, () -> estimate("unknown",values,null,null,warnings));
    }
}
