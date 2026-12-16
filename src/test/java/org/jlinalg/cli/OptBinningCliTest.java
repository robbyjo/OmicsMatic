/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OptBinningCliTest {
    @TempDir Path tmp;
    private static final String HEAD = "cell\tpseudotime\n";
    private static final String REFERENCE = "a\t-2\nb\t6\nc\t0\nd\t0\n";
    private static final String QUERY = "a\t0\nb\t1\nc\t0\nd\t0\n";

    private Path run(int expected,String ref,String... extras) throws Exception {
        Path dir = tmp.resolve("result");
        var args = new ArrayList<>(List.of("pseudotime","--reference",
                Files.writeString(tmp.resolve("reference.tsv"),HEAD+ref).toString(),"--query",
                Files.writeString(tmp.resolve("query.tsv"),HEAD+QUERY).toString(),"--out",dir.toString()));
        args.addAll(List.of(extras));
        var stderr = new ByteArrayOutputStream();
        assertEquals(expected,OptBinningCli.run(args.toArray(String[]::new),System.out,
                new PrintStream(stderr)),stderr.toString());
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected!=0) {
            assertTrue(stderr.toString().contains(expected==2?"FAIL2":"SKIP3"));
            assertTrue(Files.exists(dir.resolve("WARNINGS.md")));
            assertFalse(Files.exists(dir.resolve("splits.tsv")));
            assertFalse(Files.exists(dir.resolve("cells.tsv")));
        }
        return dir;
    }

    @Test void scaledIndependentlyWithTiesAndCommonGrid() throws Exception {
        var dir = run(0,REFERENCE,"--points","3");
        var split = Files.readAllLines(dir.resolve("splits.tsv"));
        assertEquals(List.of("reference\t1\t0.125","reference\t2\t0.625","query\t1\t0.5"),split.subList(1,split.size()));
        var cells = Files.readAllLines(dir.resolve("cells.tsv"));
        assertEquals("reference\tb\t1.0\t2",cells.get(2));
        assertEquals("reference\tc\t0.25\t1",cells.get(3));
        assertEquals("query\tb\t1.0\t1",cells.get(6));
        assertEquals("1\t0.5",Files.readAllLines(dir.resolve("grid.tsv")).get(2));
        assertTrue(Files.readAllLines(dir.resolve("summary.tsv")).get(1).endsWith("\t2\t3"));
    }

    @Test void noDistinguishableCuts() throws Exception {
        Path dir = run(0,"a\t0.5\nb\t0.50000002\n","--scale","none");
        assertTrue(Files.readAllLines(dir.resolve("summary.tsv")).get(1).endsWith("\t0\t1"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("No splits"));
        assertFalse(Files.exists(dir.resolve("grid.tsv")));
    }

    @Test void minimumLeafUsesCeiling() throws Exception {
        double[] x = new double[21];
        x[20]=1;
        assertEquals(0,OptBinningTree.fit(x,"x",new ArrayList<>()).length);
        x[19]=1;
        assertArrayEquals(new double[]{.5},OptBinningTree.fit(x,"x",new ArrayList<>()));
    }

    @Test void invalidScale() throws Exception { run(2,REFERENCE,"--scale","none"); }
    @Test void invalidGrid() throws Exception { run(2,REFERENCE,"--points","1"); }
    @Test void degenerate() throws Exception { run(2,"a\t1\nb\t1\n"); }
    @Test void duplicates() throws Exception { run(2,REFERENCE+"b\t1\n"); }
    @Test void missingTime() throws Exception { run(2,REFERENCE+"z\tNaN\n"); }
    @Test void missingProvider() throws Exception {
        run(3,REFERENCE,"--python",tmp.resolve("not-present").toString());
    }
}
