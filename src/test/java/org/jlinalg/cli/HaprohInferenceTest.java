/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.HaprohInference.*;

/** Golden per-locus state-0 posteriors and log likelihoods from hapROH 0.70 fwd_bkwd_scaled. */
final class HaprohInferenceTest {
    @Test void scaledCythonPosteriorsAcrossEmissionModelsAndMapClipping() throws Exception {
        int[] bits={2,13,1,6,9,7};
        double[] maps={0,.001,.001,.002,.11,.111};
        int[][] values={{1,1,0,1,0,1},{2,1,0,1,0,2},{4,5,0,2,0,4}};
        int[] depth={5,7,8,3,3,4};
        double[][] expected={
                {.9996145456016019,.9986699830598861,.9986699829295619,.997625841493588,.9611405215165305,.9608126365086833},
                {.9999918149054154,.9999990926242542,.9999990926193794,.999982305041405,.9060096341868186,.9059512438089713},
                {.9999902343713251,.9999935244453564,.999993524423788,.9998769309359464,.9258900930073609,.9256528139007636}};
        double[] logL={-2.2621602013595377,-4.159729530816127,-6.775125343242736};
        var p=new Parameters(1,20,300,.01,.003,.0001);
        for (Mode mode:Mode.values()) {
            int k=mode.ordinal(); var markers=new ArrayList<Marker>();
            for (int i=0;i<bits.length;i++)
                markers.add(new Marker(i+1,maps[i],new long[]{bits[i]},Integer.bitCount(bits[i]),values[k][i],depth[i]));
            var result=infer(new Panel(markers,4),mode,p);
            assertArrayEquals(expected[k],result.posterior0(),2e-12,mode.toString());
            assertEquals(logL[k],result.logLikelihood(),2e-12);
        }
    }
    @Test void firstMarkerHasPriorWithoutAnEmission() throws Exception {
        var only=new Marker(100,0,new long[]{0},0,1,0);
        var result=infer(new Panel(List.of(only),4),Mode.HAPLOID,new Parameters(1,20,300,0,0,.01));
        assertEquals(.96,result.posterior0()[0]);
        assertEquals(0,result.logLikelihood());
    }
}
