/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class SaintExpressNativeCliTest {
    @TempDir Path dir;

    @Test void controlsUseLargestMeasurementsAndKeepSeparateAllControlMean() {
        var bg = SaintExpressNativeModel.background(new int[]{0,2,8,0},2);
        assertEquals(5.0,bg.eta());
        assertEquals(25.0,bg.meanTrue());
        assertEquals(1-Math.sqrt(5.0/18),bg.dispersion(),1e-14);
        assertEquals(2,bg.controlMean());
        // TIP49 has several preys with one count among nine controls.
        var boundary = SaintExpressNativeModel.background(new int[]{0,1,0,0,0,0,0,0,0},100);
        assertEquals(0.1,boundary.dispersion());
        var zero = SaintExpressNativeModel.background(new int[]{0},100);
        assertEquals(0.1,zero.eta());
        assertEquals(0.1,zero.dispersion());
        assertEquals(-0.09,SaintExpressNativeModel.logP(0,0.1,0.1),1e-14);
    }

    @Test void bfdrExcludesAllTiesAtEveryThreshold() {
        assertArrayEquals(new double[]{.05,0,.15,0,.05},
                SaintExpressNativeModel.falseDiscovery(new double[]{.75,.95,0,.95,.75}),1e-14);
        assertArrayEquals(new double[]{0,0},SaintExpressNativeModel.falseDiscovery(new double[]{0,0}));
    }

    @Test void scalarTrustRegionRecoversAuthenticReleasedBenchmarksAndBothBounds() {
        // Objective values from the release's scalar C API on 930 weighted observations.
        double actual = SaintExpressNativePrior.minimize(0, x -> 930 * Math.log1p(Math.exp(x)) - 221 * x);
        assertEquals(-1.1656951904296875, actual, 3e-4);
        assertEquals(15, SaintExpressNativePrior.minimize(0, x -> -x), 1e-12);
        assertEquals(-15, SaintExpressNativePrior.minimize(0, x -> x), 1e-12);
    }

    private Path write(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text);
    }

    @Test void selfMeasurementsRemainAsZeroRowsAndOmittedReplicatesAreFilled() throws IOException {
        var prey = write("prey","p\t100\tB\nq\t25\nx\tGX\n");
        var bait = write("bait","t2\tB\tT\nc\tCTRL\tC\nt1\tB\tT\n");
        var interactions = write("int","t1\tB\tp\t12\nt1\tB\tq\t2\nt1\tB\tq\t5\nc\tCTRL\tq\t1\n");
        var data = SaintExpressNativeInputs.read(interactions,prey,bait);
        assertEquals(List.of("B","q","GX"),data.preyGenes());
        assertEquals(1,data.repeatedCells());
        assertArrayEquals(new int[]{0,0},data.pairs().get(0).counts());
        assertArrayEquals(new int[]{0,5},data.pairs().get(1).counts());
        assertEquals(1,data.controls()[1][0]);
        var all = SaintExpressNativeModel.fit(data,100,100);
        var top = SaintExpressNativeModel.fit(data,1,100);
        assertEquals(0,all.scores().get(0).avg());
        assertEquals(all.scores().get(1).max(),2*all.scores().get(1).avg(),1e-14);
        assertEquals(all.scores().get(1).max(),top.scores().get(1).avg(),1e-14);
    }

    @Test void completeCliReturnsBothPrecisionsAndPreservesRawInput() throws IOException {
        Path prey=write("prey","p\t25\n"), bait=write("bait","t\tB\tT\nc\tC\tC\n"),
                inter=write("int","t\tB\tp\t3\n"),out=dir.resolve("result");
        var quiet=new PrintStream(OutputStream.nullOutputStream());
        assertEquals(0,SaintExpressNativeCli.run(new String[]{"--interactions",inter.toString(),"--bait",bait.toString(),
                "--prey",prey.toString(),"--out",out.toString()},quiet,quiet));
        var text=Files.readAllLines(out.resolve("list.txt"));
        assertEquals(2,text.size());
        assertEquals(17,text.get(1).split("\\t",-1).length);
        var full=Files.readAllLines(out.resolve("scores.tsv")).get(1).split("\\t");
        assertEquals(30,Double.parseDouble(full[6]));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("COBYLA"));
        assertEquals("t\tB\tp\t3\n",Files.readString(inter));
    }

    @Test void malformedCountOrConflictingRunGetsActionableFailure() throws IOException {
        var prey=write("prey","p\n");
        var bait=write("bait","t\tB\tT\nc\tctrl\tC\n");
        for (String inter : List.of("t\tB\tp\t1.5","t\tB\tp\t-1","t\tB\tp\t65536","t\tother\tp\t3")) {
            var failure=assertThrows(IOException.class,() -> SaintExpressNativeInputs.read(write("inter",inter+"\n"),prey,bait));
            assertTrue(failure.getMessage().contains("line 1"));
        }
    }
}
