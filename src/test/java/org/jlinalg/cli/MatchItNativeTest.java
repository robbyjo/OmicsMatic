/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MatchItNativeTest {
    @TempDir Path temp;

    @Test void fittedProbabilitiesAgreeWithRBinomial() throws Exception {
        double[][] x = {{-2},{-1},{0},{1},{2},{-2},{-1},{0},{1},{2}};
        int[] y = {0,0,1,0,1,0,1,0,1,1};
        var fit = MatchItPropensity.fit(x,y,new ArrayList<>());
        assertEquals(4,fit.iterations());
        assertArrayEquals(new double[]{0,1.0120010870069842},fit.coefficients(),1e-12);
        assertArrayEquals(new double[]{.11670579126729788,.26658841746548556,.5,.73341158253451444,.88329420873270204},
                Arrays.copyOf(fit.distance(),5),1e-12);
    }

    @Test void caliperInclusiveAndAttWeightsReflectUnequalSetSizes() throws Exception {
        double[][] x = {{0},{0},{1},{4},{4}};
        int[] t = {1,0,0,1,0};
        var result = MatchItNearest.match(x,t,new double[]{.2,.21,.3,.8,.79},2,"largest","none",Map.of(0,1.0),false);
        assertEquals(List.of(1,2),result.matches().get(0));
        assertEquals(List.of(4),result.matches().get(3));
        assertArrayEquals(new double[]{1,.75,.75,1,1.5},result.weights(),1e-15);
        assertArrayEquals(new int[]{1,1,1,2,2},result.subclass());
    }

    @Test void firstMatchRoundVisitsAllFocalUnitsBeforeReusingTheirOrder() throws Exception {
        var result = MatchItNearest.match(new double[][]{{0},{0},{0},{0},{0}},new int[]{1,0,0,1,0},
                new double[]{.2,.21,.3,.8,.79},2,"largest","none",Map.of(),false);
        assertEquals(List.of(1),result.matches().get(0));
        assertEquals(List.of(4,2),result.matches().get(3));
    }

    @Test void stableScoreOrderFindsAdjacentTiedControls() throws Exception {
        var result = MatchItNearest.match(new double[][]{{0},{0},{0},{0}},new int[]{0,0,1,1},
                new double[]{.5,.5,.5,.5},1,"data","none",Map.of(),false);
        assertEquals(List.of(1),result.matches().get(2));
        assertEquals(List.of(0),result.matches().get(3));
    }

    @Test void trimToCommonSupportBeforeComputingCaliperSd() throws Exception {
        double[][] x={{-100},{0},{1},{1},{2},{100}};
        int[] t={0,1,0,1,0,0};
        var r=MatchItNearest.match(x,t,new double[]{.03,.3,.35,.7,.7,.9},1,"largest","control",Map.of(0,2.0),true);
        assertArrayEquals(new boolean[]{true,false,false,false,false,true},r.discarded());
        assertEquals(2*Math.sqrt(2.0/3.0),r.widths().get(0),1e-14);
    }

    @Test void invalidAndMissingTablesProduceActionableStatus() throws Exception {
        PrintStream sink = new PrintStream(OutputStream.nullOutputStream());
        var input = temp.resolve("input.tsv");
        String[] args = {"nearest","--data",input.toString(),"--id","id","--treatment","t","--covariates","x","--out",temp.resolve("missing").toString()};
        assertEquals(3,MatchItCli.run(args,sink,sink));
        assertTrue(Files.readString(temp.resolve("missing/WARNINGS.md")).contains("--data"));
        Files.writeString(input,"id\tt\tx\na\t0\t1\na\t1\t2\n");
        args[args.length-1] = temp.resolve("bad").toString();
        assertEquals(2,MatchItCli.run(args,sink,sink));
        assertTrue(Files.readString(temp.resolve("bad/WARNINGS.md")).contains("unique"));
        assertFalse(Files.exists(temp.resolve("bad/pairs.tsv")));
    }
}
