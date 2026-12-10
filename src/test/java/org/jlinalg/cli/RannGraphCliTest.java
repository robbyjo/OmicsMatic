/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RannGraphCliTest {
    @TempDir Path root;
    Path data, neighbors;
    String header = "query_id\trank\tindex\tneighbor_id\tdistance\n";
    String rows = "A\t1\t2\tB\t0\nA\t2\t1\tA\t0\nB\t1\t1\tA\t0\nB\t2\t2\tB\t0\n"
            + "C\t1\t3\tC\t0\nC\t2\t1\tA\t250\nD\t1\t4\tD\t0\nD\t2\t3\tC\t251\n";

    @BeforeEach void input() throws Exception {
        data = Files.writeString(root.resolve("data.tsv"), "id\tx\ty\nA\t0\t0\nB\t0\t0\nC\t150\t200\nD\t150\t451\n");
        neighbors = Files.writeString(root.resolve("neighbors.tsv"), header + rows);
    }

    int run(String dir, String... policies) {
        var args = new ArrayList<>(List.of("graph", "--data", data.toString(), "--neighbors", neighbors.toString(),
                "--max-distance", "250", "--out", root.resolve(dir).toString()));
        args.addAll(List.of(policies));
        return RannCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void includesCutoffCoincidenceAndIsolate() throws Exception {
        assertEquals(0, run("graph"));
        assertEquals(List.of("from\tto\tweight","A\tB\t0","A\tC\t250"), Files.readAllLines(root.resolve("graph/edges.tsv")));
        assertTrue(Files.readAllLines(root.resolve("graph/degree.tsv")).contains("D\t0\t0\t0"));
        assertEquals(0, run("multi", "--self", "keep", "--reciprocal", "keep"));
        assertEquals(8, Files.readAllLines(root.resolve("multi/edges.tsv")).size());
        assertTrue(Files.readAllLines(root.resolve("multi/degree.tsv")).contains("A\t5\t5\t5"));
    }

    @Test void checksEveryQueryAndReportedDistanceEvenAboveCutoff() throws Exception {
        Files.writeString(neighbors, header + rows.replace("C\t251", "C\t252"));
        assertEquals(2, run("badDistance"));
        assertFalse(Files.exists(root.resolve("badDistance/edges.tsv")));
        Files.writeString(neighbors, header + rows.substring(0,rows.indexOf("D\t1")));
        assertEquals(2, run("incomplete"));
        assertTrue(Files.readString(root.resolve("incomplete/WARNINGS.md")).contains("Missing query blocks"));
    }

    @Test void acceptsRadiusSentinelOnlyAsTrailingMissingRank() throws Exception {
        String sentinel = "0\tNA\t" + Math.sqrt(Double.MAX_VALUE);
        Files.writeString(neighbors, header + rows.replace("3\tC\t251",sentinel));
        assertEquals(0, run("radius"));
        Files.writeString(neighbors, header + rows.replace("4\tD\t0",sentinel));
        assertEquals(2, run("invalidRadius"));
    }
}
