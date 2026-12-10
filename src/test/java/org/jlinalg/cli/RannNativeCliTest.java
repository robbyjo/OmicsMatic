/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class RannNativeCliTest {
    @TempDir Path dir;
    private static final double[][] CROSS = {{-1,0},{1,0},{0,-1},{0,1},{0,0},{2,2}};

    @Test void originalTraversalControlsTheOrderOfEquidistantPoints() {
        double[] q = {0,0};
        RannTree kd = new RannTree(CROSS,false), bd = new RannTree(CROSS,true);
        int[] ordinary = {5,3,1,4,2,6};
        assertArrayEquals(ordinary,kd.nearest(q,6,RannTree.Search.STANDARD,0,0).indices());
        assertArrayEquals(ordinary,bd.nearest(q,6,RannTree.Search.STANDARD,0,0).indices());
        assertArrayEquals(new int[]{5,1,3,2,4,6},kd.nearest(q,6,RannTree.Search.PRIORITY,0,0).indices());
        assertArrayEquals(new int[]{5,2,3,4,1,6},bd.nearest(q,6,RannTree.Search.PRIORITY,0,0).indices());
    }

    @Test void fixedRadiusIncludesExactBoundaryAndFillsEveryRemainingRank() {
        for (boolean bd : List.of(false,true)) {
            RannTree tree = new RannTree(CROSS,bd);
            var r = tree.nearest(new double[]{1,1},6,RannTree.Search.RADIUS,0,1);
            assertArrayEquals(new int[]{2,4,0,0,0,0},r.indices());
            assertArrayEquals(new double[]{1,1,Double.MAX_VALUE,Double.MAX_VALUE,Double.MAX_VALUE,Double.MAX_VALUE},r.squaredDistances());
            assertArrayEquals(new int[]{5,0},tree.nearest(new double[]{0,0},2,RannTree.Search.RADIUS,0,0).indices());
        }
    }

    @Test void approximationVisitsDifferentNeighborsAsInOriginal() {
        double[][] x = {{13,-3},{-17,-20},{7,8},{1,-4},{-11,8},{19,12},{6,7},{-9,0},{-16,-20}};
        double[] q = {9,-19};
        RannTree tree = new RannTree(x,false);
        assertArrayEquals(new int[]{1,4},tree.nearest(q,2,RannTree.Search.STANDARD,0,0).indices());
        var approximate = tree.nearest(q,2,RannTree.Search.STANDARD,2,0);
        assertArrayEquals(new int[]{4,9},approximate.indices());
        assertArrayEquals(new double[]{289,626},approximate.squaredDistances());
    }
    private int cli(String... args) {
        return RannNativeCli.run(args,new PrintStream(OutputStream.nullOutputStream()),new PrintStream(OutputStream.nullOutputStream()));
    }

    @Test void sampleIdsRemainAlignedAndRadiusMissesAreExplicit() throws IOException {
        Path data = dir.resolve("data.tsv");
        Files.writeString(data, "id\tx\ty\nfirst\t-1\t0\nsecond\t-1\t-0\nthird\t1\t0\n");
        Path self = dir.resolve("self");
        assertEquals(0, cli("--data", data.toString(), "--out", self.toString()));
        var rows = Files.readAllLines(self.resolve("neighbors.tsv"));
        assertEquals(10, rows.size());
        assertEquals("query_id\trank\tindex\tneighbor_id\tdistance", rows.get(0));
        assertEquals("first\t1\t2\tsecond\t0.0", rows.get(1));
        assertEquals("first\t2\t1\tfirst\t0.0", rows.get(2));
        Path query = dir.resolve("query.tsv"), output = dir.resolve("radius");
        Files.writeString(query, "id\tx\ty\nobserver\t100\t100\n");
        assertEquals(0, cli("--data", data.toString(), "--query", query.toString(), "--searchtype", "radius",
                "--k", "1", "--radius", "0", "--out", output.toString()));
        assertEquals("observer\t1\t0\tNA\t" + Math.sqrt(Double.MAX_VALUE),
                Files.readAllLines(output.resolve("neighbors.tsv")).get(1));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("index 0"));
        assertEquals(2, cli("--data", data.toString(), "--treetype", "bd", "--out", dir.resolve("bd").toString()));
    }

    @Test void rejectsIncompatibleAxesAndInvalidK() throws IOException {
        Path data = dir.resolve("data.tsv"), query = dir.resolve("query.tsv");
        Files.writeString(data, "id\tx\ty\na\t0\t1\n");
        Files.writeString(query, "id\ty\tx\nq\t1\t0\n");
        assertEquals(2, cli("--data", data.toString(), "--query", query.toString(), "--out", dir.resolve("badquery").toString()));
        assertEquals(2, cli("--data", data.toString(), "--k", "2", "--out", dir.resolve("badk").toString()));
        assertEquals(3, cli("--data", dir.resolve("missing.tsv").toString(), "--out", dir.resolve("missing").toString()));
    }
}
