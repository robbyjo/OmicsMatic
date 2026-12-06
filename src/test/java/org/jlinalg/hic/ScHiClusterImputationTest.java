/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.hic;

import org.junit.jupiter.api.Test;
import java.util.List;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.hic.ScHiClusterImputation.*;

class ScHiClusterImputationTest {
    private static final int[] ROW = {0,0,1,1,2,2,3,4,4,5,6};
    private static final int[] COL = {0,1,2,6,3,5,4,5,6,6,6};
    private static final double[] COUNT = {63,2,3,7,6,1,8,5,4,9,10};

    private static Result run(Options options) {
        return impute(7, ROW, COL, COUNT, true, options);
    }

    // Frozen with v1.3.2 impute_chromosome.py, SciPy 1.3.0 and numpy 1.16.4.
    // The input fetch supplied the expanded symmetric matrix; write_coo captured its CSR result.
    @Test void mirrorConvolutionFullWalkAndDistanceFilter() {
        var o = new Options(100,true,1.5,.9,.41,.001,5000,200,300,0);
        var r = run(o);
        assertArrayEquals(new int[]{0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,5,5,6},r.row());
        assertArrayEquals(new int[]{0,1,2,3,1,2,3,4,2,3,4,5,3,4,5,6,4,5,6,5,6,6},r.col());
        assertArrayEquals(new float[]{
                .077410117f,.186724007f,.157862380f,.109612025f,.085243583f,.164258048f,.135332182f,
                .106708251f,.091604561f,.174075171f,.149738714f,.135486543f,.095440015f,.185694650f,
                .159498245f,.144745305f,.105978757f,.190113828f,.187334344f,.103053741f,.197426498f,
                .105553806f},r.values(),2e-6f);
        assertEquals(1,r.windows().size());
        var w = r.windows().get(0);
        assertEquals(0,w.start()); assertEquals(7,w.size()); assertEquals(5,w.iterations());
        assertEquals(.00066688145,w.delta(),2e-7); assertTrue(w.converged());
    }

    @Test void firstMiddleAndOffGridLastWindowMasks() {
        var r = run(new Options(100,false,0,1,.5,.02,400,200,200,0));
        assertEquals(List.of(0,2,3),r.windows().stream().map(Window::start).toList());
        assertEquals(List.of(7,7,5),r.windows().stream().map(Window::iterations).toList());
        assertTrue(r.windows().stream().allMatch(w -> w.converged() && w.size()==4));
        assertArrayEquals(new int[]{0,0,0,1,1,1,2,2,2,3,3,3,4,4,4,5,5,6},r.row());
        assertArrayEquals(new int[]{0,1,2,1,2,3,2,3,4,3,4,5,4,5,6,5,6,6},r.col());
        assertArrayEquals(new float[]{
                .179049328f,.491672009f,.134613201f,.178892151f,.266505331f,.105272576f,.199115425f,
                .365912318f,.110978849f,.162933499f,.279662639f,.121747732f,.155927747f,.295618057f,
                .233435646f,.164522722f,.429053009f,.206202343f},r.values(),2e-6f);
    }

    @Test void thresholdIsStrictAndAppliedAfterNormalization() {
        var thresholded = run(new Options(100,false,0,1,.5,.02,400,200,200,.25));
        assertArrayEquals(new int[]{0,1,2,3,4,5},thresholded.row());
        assertArrayEquals(new int[]{1,2,3,4,5,6},thresholded.col());
        assertArrayEquals(new float[]{.491672009f,.266505331f,.365912318f,.279662639f,.295618057f,
                .429053009f},thresholded.values(),2e-6f);
        float largest = thresholded.values()[0];
        assertEquals(0,run(new Options(100,false,0,1,.5,.02,400,200,200,largest)).values().length);
    }

    @Test void restartOneBypassesWindowsAndMatchesExpandedSquareStorage() {
        var o = new Options(100,false,0,1,1,.01,400,200,200,0);
        var r = run(o);
        assertEquals(List.of(new Window(0,7,0,0,true)),r.windows());
        assertArrayEquals(new int[]{0,1,2,3,4,4,5},r.row());
        assertArrayEquals(new int[]{1,2,3,4,5,6,6},r.col());
        assertArrayEquals(new float[]{.663514495f,.255748063f,.541078508f,.499144644f,.318481386f,
                .192928702f,.497176409f},r.values(),2e-6f);
        int[] a = new int[ROW.length*2], b = new int[a.length]; double[] c = new double[a.length];
        for (int i=0; i<ROW.length; i++) {
            a[2*i]=ROW[i]; b[2*i]=COL[i]; a[2*i+1]=COL[i]; b[2*i+1]=ROW[i]; c[2*i]=c[2*i+1]=COUNT[i];
        }
        var expanded=impute(7,a,b,c,false,o);
        assertArrayEquals(r.row(),expanded.row()); assertArrayEquals(r.col(),expanded.col());
        assertArrayEquals(r.values(),expanded.values());
    }

    @Test void isolatedBinsStrictToleranceAndIterationCap() {
        int[] i={0,1,2}; double[] ignoredDiagonal={2,9,5};
        var capped=impute(3,i,i,ignoredDiagonal,true,new Options(100,false,0,1,.5,0,300,100,0,0));
        assertEquals(List.of(new Window(0,3,30,0,false)),capped.windows());
        assertArrayEquals(i,capped.row()); assertArrayEquals(i,capped.col());
        assertArrayEquals(new float[]{1,1,1},capped.values(),1e-6f);
        var converged=impute(3,i,i,ignoredDiagonal,true,new Options(100,false,0,1,.5,1e-6,300,100,0,0));
        assertEquals(List.of(new Window(0,3,1,0,true)),converged.windows());
    }

    @Test void veryLongSparseChromosomeAvoidsQuadraticMasks() {
        int bins=25_000;
        var r=impute(bins,new int[]{0},new int[]{1},new double[]{2},true,
                new Options(10_000,false,0,1,1,.01,500_000_000,10_000_000,10_000,0));
        assertEquals(bins-1,r.values().length); assertEquals(0,r.row()[0]); assertEquals(1,r.col()[0]);
        assertEquals(bins-1,r.row()[bins-2]); assertEquals(bins-1,r.col()[bins-2]);
    }

    @Test void hugeStepKeepsBothUpstreamWindowStartsAndEquivalentMasks() {
        var huge=run(new Options(1,false,0,1,.5,.01,4,Long.MAX_VALUE,3,0));
        var large=run(new Options(1,false,0,1,.5,.01,4,1000,3,0));
        assertEquals(List.of(0,3),huge.windows().stream().map(Window::start).toList());
        assertArrayEquals(large.row(),huge.row()); assertArrayEquals(large.col(),huge.col());
        assertArrayEquals(large.values(),huge.values());
    }

    @Test void malformedCooOrLocalWindowFailsBeforeReturningAPartialResult() {
        var o=new Options(100,false,0,1,.5,.01,400,100,500,0);
        assertThrows(IllegalArgumentException.class,() -> impute(7,new int[]{0},new int[]{7},new double[]{1},true,o));
        assertThrows(IllegalArgumentException.class,() -> impute(7,new int[]{2},new int[]{1},new double[]{1},true,o));
        assertThrows(IllegalArgumentException.class,() -> impute(7,new int[]{0},new int[]{1},new double[]{Double.NaN},true,o));
        assertThrows(IllegalArgumentException.class,() -> run(new Options(100,false,0,1,.5,.01,400,99,500,0)));
    }
}
