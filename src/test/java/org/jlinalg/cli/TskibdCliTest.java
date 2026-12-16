/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TskibdCliTest {
    @TempDir Path root;
    private static final String HEADER="Id1\tId2\tStart\tEnd\tAncestor\tTmrca\tHasMutation\n";
    private Path file(String name,String value) throws IOException {
        Path p=root.resolve(name); Files.writeString(p,value);return p;
    }
    @Test void variableMapUsesImplicitZeroAndMeanTerminalRate() throws Exception {
        var map=TskibdRate.read(file("map","5 2\n10 3\n"));
        assertEquals(0,map.toCm(0));assertEquals(2,map.toCm(5));
        assertEquals(2.4,map.toCm(7),1e-12);assertEquals(6,map.toCm(20),1e-12);
        assertEquals(5,TskibdRate.constant(10).toCm(50),1e-12);
    }
    @Test void malformedMapsAreRejected() throws Exception {
        for (String input:new String[]{"","0 0\n","0 0\n10 0\n","10 1\n5 2\n","bp cM\n","3 NaN\n"})
            assertThrows(IOException.class,()->TskibdRate.read(file("map",input)));
        assertThrows(IllegalArgumentException.class,()->TskibdRate.constant(0));
    }
    @Test void genuineEmptyAndRoundedTimesAreValid() throws Exception {
        var rate=TskibdRate.constant(10);double[] times={0,0,7.123456789};
        assertEquals(0,TskibdCli.verify(file("empty",HEADER),2,times,40,1,rate));
        assertEquals(1,TskibdCli.verify(file("one",HEADER+"1\t0\t0\t40\t2\t7.12346\t1\n"),2,times,40,1,rate));
    }
    @Test void checksThresholdPairBoundsAndNodeTimes() throws Exception {
        var rate=TskibdRate.constant(10);double[] times={0,0,7};
        for (String row:new String[]{"1 0 0 10 2 7 1","1 0 0 40 2 9 1","0 1 0 40 2 7 1","1 0 0 41 2 7 1","1 0 0 40 2 7 2","1 0 0 40 4 7 1"})
            assertThrows(IOException.class,()->TskibdCli.verify(file("bad",HEADER+row.replace(' ','\t')+"\n"),2,times,40,1,rate));
    }
    @Test void checksBothSourceMapModesAndChromosome() throws Exception {
        TskibdCli.verifyMap(file("positive","18 . 1e-06 1\n18 . 2 2000000\n"),18,2000000,1000000);
        TskibdCli.verifyMap(file("negative","18 . -1 1\n18 . -2e+06 2000000\n"),18,2000000,-1);
        assertThrows(IOException.class,()->TskibdCli.verifyMap(file("bad","17 . 1 1\n18 . 2 3\n"),18,3,1));
    }
    @Test void unavailableRuntimeAndCliErrorsAreVisible() {
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->TskibdCli.authenticate(root.resolve("missing")));
        var bytes=new ByteArrayOutputStream();var log=new PrintStream(bytes);
        assertEquals(0,TskibdCli.run(new String[]{"--help"},log,log));assertTrue(bytes.toString().contains("extract-original"));
        assertEquals(2,TskibdCli.run(new String[]{"unknown"},log,log));
        assertEquals(2,TskibdCli.run(new String[]{"extract-original","--map","m","--bp-per-cm","1","--out",root.resolve("error").toString()},log,log));
    }
}
