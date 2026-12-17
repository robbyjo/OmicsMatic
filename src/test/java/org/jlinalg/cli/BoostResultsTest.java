/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BoostResultsTest {
    @TempDir Path tmp;
    private double[] read(String row,boolean prob) throws Exception {
        return BoostResults.vector(new BufferedReader(new StringReader(row)),1,prob?"R1":"6/20",2,prob);
    }
    @Test void roundsOnlySmallFloatErrors() throws Exception {
        assertArrayEquals(new double[]{.5,.5},read("1\tR1\t.50000001\t.50000001",true),1e-12);
        for (String s:List.of("0\t0","0.5\t0.49","1\t1","NaN\t0","0\tInfinity","-0.1\t1.1"))
            assertThrows(IOException.class,()->read("1\tR1\t"+s,true));
    }
    @Test void checksDimensionsAliasesAndOrder() {
        for (String s:List.of("","2\tR1\t.5\t.5","1\tR2\t.5\t.5","1\tR1\t.5","1\tR1\t0\t1\t0"))
            assertThrows(IOException.class,()->read(s,true));
    }
    @Test void checksGainAndModelCounts() throws Exception {
        assertArrayEquals(new double[]{0,0},read("1\t6\t20\t0\t0",false));
        for (String s:List.of("1\t6\t19\t.5\t.5","1\t5\t20\t1\t0","1\t6\t20\t.1\t.2"))
            assertThrows(IOException.class,()->read(s,false));
    }
    @Test void selectsSmallestMaximizer() throws Exception {
        BoostResults.tuning(tmp,Map.of(200,.96,50,.91,100,.96));
        var lines=Files.readAllLines(tmp.resolve("tuning.tsv"));
        assertEquals(List.of("100\t0.96\ttrue"),lines.stream().filter(s->s.endsWith("true")).toList());
    }
}
