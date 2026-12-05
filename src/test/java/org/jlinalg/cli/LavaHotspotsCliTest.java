/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class LavaHotspotsCliTest {
    @TempDir Path directory;
    private static final String HEADER = "locus\tphen1\tphen2\trho\tp\n";

    @Test void appliesStrictDecimalThresholdAndRanksTies() throws Exception {
        Path input = directory.resolve("bivar.tsv");
        Files.writeString(input, HEADER + "A\tx\ty\t-0.3\t0.00499999999999999999\n"
                + "A\tx\tz\t0.7\t0.005\n" + "B\tx\ty\tNA\t0.001\n" + "C\tx\ty\t0.3\tNA\n");
        var out = new ByteArrayOutputStream();
        var err = new ByteArrayOutputStream();
        assertEquals(0, LavaHotspotsCli.run(new String[]{"--bivar",input.toString(),"--tests","10"},
                new PrintStream(out), new PrintStream(err)));
        var lines = out.toString().lines().toList();
        assertTrue(lines.get(1).startsWith("1\tA\t2\t2\t1\t0\t1\t0\t0\t"));
        assertTrue(lines.get(2).startsWith("1\tB\t1\t1\t1\t0\t0\t0\t1\t"));
        assertTrue(lines.get(3).startsWith("3\tC\t1\t0\t0\t0\t0\t0\t0\tNA"));
        assertTrue(err.toString().contains("Supplied 4 of 10"));
        assertTrue(err.toString().contains("missing p"));
        assertTrue(err.toString().contains("missing rho"));
    }

    @Test void rejectsReversedDuplicatePairBeforeWritingResults() throws Exception {
        Path input = directory.resolve("duplicate.tsv");
        Files.writeString(input, HEADER + "739\tANX\tMD\t1\t0.01\n739\tMD\tANX\t1\t0.01\n");
        var out = new ByteArrayOutputStream();
        var err = new ByteArrayOutputStream();
        assertEquals(2, LavaHotspotsCli.run(new String[]{"--bivar",input.toString(),"--tests","2"},
                new PrintStream(out), new PrintStream(err)));
        assertEquals(0, out.size());
        assertTrue(err.toString().contains("Duplicate trait pair"));
    }
}
