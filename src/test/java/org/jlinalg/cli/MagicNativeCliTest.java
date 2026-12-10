/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class MagicNativeCliTest {
    @TempDir Path dir;

    private Path file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text);
    }

    private int run(Path expr, String out, String... options) {
        var args = new ArrayList<>(List.of("--expression", expr.toString(), "--out", dir.resolve(out).toString()));
        args.addAll(List.of(options));
        try (var quiet = new PrintStream(OutputStream.nullOutputStream())) {
            return MagicNativeCli.run(args.toArray(String[]::new), quiet, quiet);
        }
    }

    @Test void binaryGraphIncludesSelfAveragesDirectionsAndAlignsCells() throws IOException {
        Path e = file("x.tsv", "cell\tA\tB\nc0\t8\t1\nc1\t2\t1\nc2\t20\t1\n");
        Path c = file("c.tsv", "cell\tPC1\nc2\t3\nc0\t0\nc1\t1\n");
        assertEquals(0, run(e, "one", "--coordinates", c.toString(), "--knn", "1", "--decay", "none",
                            "--t", "1", "--export-graph", "true"));
        List<String> rows = Files.readAllLines(dir.resolve("one/imputed.tsv"));
        assertEquals("cell\tA\tB", rows.get(0));
        double[] expected = {5,8,14};
        for (int i = 0; i < expected.length; i++) {
            var fields = rows.get(i+1).split("\t");
            assertEquals("c"+i, fields[0]);
            assertEquals(expected[i], Double.parseDouble(fields[1]), 1e-14);
            assertEquals(1, Double.parseDouble(fields[2]), 1e-14);
        }
        Path graph = dir.resolve("one/graph.tsv");
        assertTrue(Files.readString(graph).contains("c1\tc2\t0.5\t0.2"));
        assertEquals(0, run(e, "from-edge", "--graph", graph.toString(), "--t", "1"));
        assertEquals(-1, Files.mismatch(dir.resolve("one/imputed.tsv"), dir.resolve("from-edge/imputed.tsv")));
    }

    @Test void adaptiveKernelUsesKthNonselfDistanceAndDropsWeakDirectionsBeforeSymmetry() throws IOException {
        Path x = file("x.tsv","cell\tA\na\t0\nb\t1\nc\t4\nd\t30\n");
        assertEquals(0,run(x,"weighted","--knn","1","--knn-max","3","--decay","2","--export-graph","true"));
        var values = new HashMap<String,Double>();
        var edges = Files.readAllLines(dir.resolve("weighted/graph.tsv"));
        for (String row : edges.subList(1,edges.size())) {
            var v = row.split("\t"); values.put(v[0]+v[1],Double.parseDouble(v[2]));
        }
        assertEquals(1,values.get("aa"),0);
        assertEquals(Math.exp(-1),values.get("ab"),1e-12);
        // From a, exp(-16) is below 1e-4. The c -> a term survives with bandwidth 3.
        assertEquals(Math.exp(-16.0/9)/2,values.get("ac"),1e-12);
        assertEquals(values.get("ac"),values.get("ca"));
    }

    @Test void shortNamedSubsetForcesExactAndKeepsExpressionGeneOrder() throws IOException {
        var rows = new StringBuilder("cell\tA\tB\tC\tD\tE\n");
        for (int i=0;i<28;i++) {
            rows.append("c").append(i);
            for (int j=0;j<5;j++) rows.append('\t').append(i*.09+Math.cos(i*.61+j*.78)+Math.sin(i*i*.2+j*i));
            rows.append('\n');
        }
        Path e=file("signals.tsv",rows.toString());
        Path chosen=file("genes.txt","E\nAbsent\nA\n");
        assertEquals(0,run(e,"exact","--n-pca","3","--genes",chosen.toString()));
        assertEquals(0,run(e,"short","--n-pca","3","--genes",chosen.toString(),"--solver","approximate"));
        assertEquals("cell\tA\tE",Files.readAllLines(dir.resolve("short/imputed.tsv")).get(0));
        assertEquals(-1,Files.mismatch(dir.resolve("short/imputed.tsv"),dir.resolve("exact/imputed.tsv")));
        assertTrue(Files.readString(dir.resolve("short/WARNINGS.md")).contains("absent"));
        assertEquals(0,run(e,"projected","--n-pca","3","--solver","approximate"));
        assertEquals(0,run(e,"ambient","--n-pca","3","--solver","exact"));
        assertNotEquals(-1,Files.mismatch(dir.resolve("projected/imputed.tsv"),dir.resolve("ambient/imputed.tsv")));
    }

    @Test void boundaryTiesWarnAndInvalidInputsWithholdOutput() throws IOException {
        Path e=file("x.tsv","cell\tA\na\t1\nb\t2\nc\t3\nd\t4\n");
        Path c=file("c.tsv","cell\tC\na\t0\nb\t0\nc\t0\nd\t1\n");
        assertEquals(0,run(e,"ties","--coordinates",c.toString(),"--decay","none","--knn","1"));
        var warnings=Files.readString(dir.resolve("ties/WARNINGS.md"));
        assertTrue(warnings.contains("equally distant"));
        assertTrue(warnings.contains("coincident"));
        assertEquals(2,run(e,"auto","--t","auto"));
        assertEquals(2,run(e,"cap","--knn","3"));
        assertEquals(2,run(e,"bad","--graph",file("g.tsv","cell\tneighbor\taffinity\ttransition\na\tb\t1\t1\n").toString()));
        assertFalse(Files.exists(dir.resolve("bad/imputed.tsv")));
    }
}
