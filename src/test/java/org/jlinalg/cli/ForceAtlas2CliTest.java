/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ForceAtlas2CliTest {
    @TempDir Path dir;
    private static final String TWO = "A\t-1\t0\nB\t1\t0\n";
    private static final String ONE = "B\tA\t0.5\n";

    private Path run(int code, String pcs, String graph, String steps) throws Exception {
        Path cells = dir.resolve("cells.tsv"), edges = dir.resolve("edges.tsv"), out = dir.resolve("out");
        if (pcs != null) Files.writeString(cells,"cell\tpc1\tpc2\n" + pcs);
        Files.writeString(edges,"source\ttarget\tweight\n" + graph);
        String[] opts = {"embed","--cells",cells.toString(),"--edges",edges.toString(),
                "--iterations",steps,"--out",out.toString()};
        var buf = new ByteArrayOutputStream();
        try (var log = new PrintStream(buf)) {
            assertEquals(code,ForceAtlas2Cli.run(opts,log,log),buf::toString);
        }
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        if (code != 0) {
            String tag = code == 2 ? "FAIL2" : "SKIP3";
            assertTrue(buf.toString().contains(tag));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            assertFalse(Files.exists(out.resolve("embedding.tsv")));
        }
        return out;
    }

    @Test void analyticFirstStepIncludesBothLeafUpdates() throws Exception {
        var rows = Files.readAllLines(run(0,TWO,ONE,"1").resolve("embedding.tsv"));
        assertEquals("cell\tFA1\tFA2",rows.get(0));
        // Net force magnitude is 8 (repulsion) - 2 (gravity) - 1 (attraction).
        double speed = Math.sqrt(.05*Math.sqrt(2)) / 2;
        double shift = 5*speed/(1+Math.sqrt(10*speed));
        assertEquals(-1-shift,Double.parseDouble(rows.get(1).split("\t")[1]),1e-13);
        assertEquals(1+shift,Double.parseDouble(rows.get(2).split("\t")[1]),1e-13);
        assertEquals(0,Double.parseDouble(rows.get(1).split("\t")[2]));
    }

    @Test void coincidentAndIsolatedCellsKeepTheirIdentities() throws Exception {
        Path out = run(0,TWO+"C\t0\t0\nD\t0\t0\n", ONE+"C\tA\t1\n","10");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 isolated"));
        var rows = Files.readAllLines(out.resolve("embedding.tsv")).subList(1,5);
        assertEquals(List.of("A","B","C","D"),rows.stream().map(r->r.split("\t")[0]).toList());
        for (String row : rows) {
            String[] fields = row.split("\t");
            assertTrue(Double.isFinite(Double.parseDouble(fields[1])));
            assertTrue(Double.isFinite(Double.parseDouble(fields[2])));
        }
    }

    @Test void missingCells() throws Exception { run(3,null,ONE,"1"); }
    @Test void reverseDuplicate() throws Exception { run(2,TWO,ONE+"A\tB\t0.4\n","1"); }
    @Test void noTraction() throws Exception { run(2,"A\t0\t0\nB\t0\t0\n",ONE,"1"); }
    @Test void nonfiniteCoordinates() throws Exception { run(2,TWO+"C\tNaN\t1\n",ONE,"1"); }
    @Test void unknownEndpoint() throws Exception { run(2,TWO,"B\tC\t1\n","1"); }
    @Test void negativeWeight() throws Exception { run(2,TWO,"B\tA\t-1\n","1"); }
    @Test void zeroSteps() throws Exception { run(2,TWO,ONE,"0"); }
}
