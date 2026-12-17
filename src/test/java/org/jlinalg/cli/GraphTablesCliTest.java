/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GraphTablesCliTest {
    @TempDir Path dir;

    private void check(int expected,String needle,String nodes,String edges,String numbers) throws IOException {
        Path g = Files.writeString(dir.resolve("nodes.tsv"),"name\tx\n"+nodes);
        Path a = Files.writeString(dir.resolve("edges.tsv"),"from\tto\timportance\n"+edges);
        Path dst = dir.resolve("out");
        var args = new String[]{"convert","--nodes",g.toString(),"--edges",a.toString(),"--node-numbers",numbers,
                "--edge-numbers","importance",
                "--rscript",dir.resolve("no-R").toString(),"--out",dst.toString()};
        var stream = new ByteArrayOutputStream();
        try (var log = new PrintStream(stream)) {
            assertEquals(expected,GraphTablesCli.run(args,log,log),stream::toString);
        }
        String text = stream.toString();
        assertTrue(text.contains(needle),text);
        assertTrue(text.contains(expected==3 ? "SKIP3" : "FAIL2"),text);
        assertTrue(Files.exists(dst.resolve("WARNINGS.md")));
        assertTrue(Files.exists(dst.resolve("analysis-status.json")));
        try (var files = Files.list(dst)) {
            assertFalse(files.anyMatch(f -> f.toString().matches(".*\\.(tsv|rds|input|types|R)")));
        }
    }

    private static final String NODES = "A\tNA\nB\t1\nC\t\n";
    private static final String EDGES = "B\tA\t0.1\n";

    @Test void validGraphWithIsolateAndMissingValuesSkipsUnavailableRuntime() throws IOException {
        check(3,"Cannot start",NODES,EDGES+"B\tA\t0.2\nB\tB\t0.5\n","x");
    }

    @Test void missingEndpoint() throws IOException {
        check(2,"Unknown endpoint Z",NODES,"B\tZ\t0.2\n","x");
    }

    @Test void repeatedName() throws IOException {
        check(2,"Repeated node A",NODES+"A\t0.7\n",EDGES,"x");
    }

    @Test void nonFiniteWeight() throws IOException {
        check(2,"finite importance",NODES,"A\tB\tNaN\n","x");
    }

    @Test void cannotRetypeNodeIds() throws IOException {
        check(2,"Check --node-numbers",NODES,EDGES,"name");
    }

    @Test void repeatedType() throws IOException {
        check(2,"Check --node-numbers",NODES,EDGES,"x,x");
    }

    @Test void emptyEdges() throws IOException {
        check(2,"Empty edges table",NODES,"","x");
    }
}
