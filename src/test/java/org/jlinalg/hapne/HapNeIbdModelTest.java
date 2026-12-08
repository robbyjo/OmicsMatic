/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.hapne;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class HapNeIbdModelTest {
    final double[] edges={.025,.03,.05,.10}, lengths={1,.6}, phi={1,2,3};
    final double[][] obs={{400,850,200},{250,410,150}};

    @Test void constantAndBottleneckPredictionsMatchOriginalSMCPrime() {
        var constant=HapNeIbdModel.evaluate(obs,lengths,edges,100,phi,new HapNeHistory(new double[]{0},new double[]{10000}));
        assertArrayEquals(new double[]{489.0555104855552,710.3864226832812,299.18833119199877},constant.expected()[0],2e-10);
        var h=new HapNeHistory(new double[]{0,12,50},new double[]{20000,3500,9000});
        var result=HapNeIbdModel.evaluate(obs,lengths,edges,100,phi,h);
        assertArrayEquals(new double[]{945.7761649263015,1565.868683202888,676.1052842660336},result.expected()[0],1e-8);
        assertArrayEquals(new double[]{567.4656989557809,939.5212099217326,405.6631705596201},result.expected()[1],1e-8);
        assertTrue(result.residual()[0][0]<0);
    }
    @Test void likelihoodAndKnownConstantSizeUseFullHaplotypePairCount() {
        var h=new HapNeHistory(new double[]{0},new double[]{23000});
        var exact=HapNeIbdModel.evaluate(obs,lengths,edges,100,phi,h);
        var estimated=HapNeIbdModel.constant(exact.expected(),lengths,edges,100,phi);
        assertEquals(23000,estimated.ne()[0],.02);
        assertTrue(estimated.model().loss()<1e-9);
        var empty=HapNeIbdModel.evaluate(new double[2][3],lengths,edges,100,phi,h);
        assertEquals(-Math.sqrt(2*empty.expected()[1][1]/2),empty.residual()[1][1],1e-12);
    }
    @Test void exponentialKnotConversionUsesSourceYearGridAndAncestralTail() {
        var h=HapNeHistory.exponential(new double[]{0,2,4},new double[]{400,1600,400});
        assertArrayEquals(new double[]{0,1,2,3},h.starts(),0);
        assertArrayEquals(new double[]{400,800,1600,800},h.sizes(),1e-9);
        assertEquals(1,new HapNeHistory(new double[]{0},new double[]{2}).clipped());
        assertThrows(IllegalArgumentException.class,()->new HapNeHistory(new double[]{1},new double[]{1000}));
        assertEquals(2*Math.expm1(Math.log(4)/2)*Math.expm1(Math.log(4)/2),
                HapNeIbdModel.penalty(new double[]{0,2,4},new double[]{Math.log(400),Math.log(1600),Math.log(400)},1),1e-12);
    }
    @Test void sourceDispersionIncludesEmptyInteriorBinsAndSampleVariance() {
        var p=HapNeIbdModel.dispersion(new double[][]{{4,0},{0,0}},new double[]{1,1});
        assertArrayEquals(new double[]{4,0},p,1e-12);
        assertThrows(IllegalArgumentException.class,()->HapNeIbdModel.dispersion(new double[][]{{1}},new double[]{1}));
    }
}
