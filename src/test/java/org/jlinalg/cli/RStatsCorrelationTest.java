/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class RStatsCorrelationTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream stderr = new ByteArrayOutputStream();

    private int run(String name, String input, String... options) {
        var args = new ArrayList<>(List.of("cor","--x","A","--input",tmp.resolve(input).toString(),
                "--out",tmp.resolve(name).toString()));
        args.addAll(List.of(options));
        return RStatsCli.run(args.toArray(String[]::new),new PrintStream(OutputStream.nullOutputStream()),
                new PrintStream(stderr));
    }

    @Test void matrixPreservesOrderAndPairwiseMissingness() throws Exception {
        try (var stream = new GZIPOutputStream(Files.newOutputStream(tmp.resolve("m.gz")))) {
            stream.write("id\tB\tA\tC\ns1\t1\t4\t2\ns2\t2\t3\t2\ns3\t3\t2\t2\ns4\tNA\t1\t2\n".getBytes());
        }
        assertEquals(0,run("matrix","m.gz","--screen-id","id","--method","pearson"),stderr.toString());
        var rows = Files.readAllLines(tmp.resolve("matrix/correlations.tsv"));
        assertEquals(4,rows.size());
        assertTrue(rows.get(1).startsWith("B\tpearson\ttwo.sided\t3\t1\t-1.0\t-Inf\t0.0\tNA\tNA"));
        assertTrue(rows.get(2).startsWith("A\tpearson\ttwo.sided\t4\t0\t1.0"));
        assertTrue(rows.get(3).contains("CONSTANT"));
        assertTrue(stderr.toString().contains("Omitted 1"));
        assertTrue(Files.readString(tmp.resolve("matrix/WARNINGS.md")).contains("Undefined P"));
    }

    @Test void tiedGroupsCanBeInterleavedAndExactFalseIsExplicit() throws Exception {
        Files.writeString(tmp.resolve("in"),"g\tA\tB\nB\t1\t2\nA\t0\t5\nB\t1\t4\nA\t1\t6\nB\t2\t5\nA\t2\t7\nB\t\t42\n");
        for (String mode : List.of("auto","true","false")) {
            stderr.reset();
            assertEquals(0,run(mode,"in","--group","g","--y","B","--method","spearman",
                    "--exact",mode,"--alternative","greater"),stderr.toString());
            var rows = Files.readAllLines(tmp.resolve(mode+"/correlations.tsv"));
            assertTrue(rows.get(1).startsWith("B\tspearman\tgreater\t3\t1"));
            assertTrue(rows.get(1).endsWith("SPEARMAN_T\ttrue"));
            assertTrue(rows.get(2).endsWith((mode.equals("false") ? "SPEARMAN_T" : "PERMUTATION")+"\tfalse"));
            assertEquals(!mode.equals("false"),stderr.toString().contains("groups with ties"));
        }
    }

    @Test void partialResultsAreNotAdmitted() throws Exception {
        Files.writeString(tmp.resolve("in"),"g\tA\tB\nx\t1\t1\nx\t2\t2\nx\t3\t3\ny\t1\t1\n");
        assertEquals(2,run("bad","in","--group","g","--y","B","--method","pearson"));
        assertFalse(Files.exists(tmp.resolve("bad/correlations.tsv")));
        assertTrue(stderr.toString().contains("Group y"));
        assertTrue(Files.readString(tmp.resolve("bad/WARNINGS.md")).contains("FAIL2"));
        assertEquals(2,run("dup","in","--screen-id","g","--method","pearson"));
        assertTrue(stderr.toString().contains("Duplicate sample"));
    }

    @Test void missingInputHasActionableSkip() throws Exception {
        assertEquals(3,run("missing","no.tsv","--y","B","--method","spearman"));
        assertFalse(Files.exists(tmp.resolve("missing/correlations.tsv")));
        assertTrue(Files.readString(tmp.resolve("missing/WARNINGS.md")).contains("Restore"));
        assertTrue(stderr.toString().contains("SKIP3"));
    }

    @Test void rejectConflictingAndMalformedInputs() throws Exception {
        Files.writeString(tmp.resolve("in"),"A\tB\n1\t1\n2\t2\n3\t4\n");
        assertEquals(2,run("a","in","--y","B","--method","spearman","--confidence","0.95"));
        assertEquals(2,run("b","in","--y","B","--method","pearson","--exact","true"));
        assertEquals(2,run("c","in","--y","B","--method","pearson","--screen-id","g"));
        assertEquals(2,run("d","in","--y","B","--method","spearman","--exact","yes"));
        assertEquals(2,run("e","in","--y","B","--method","pearson","--alternative","up"));
        assertEquals(0,run("f","in","--y","B","--method","pearson","--confidence","0.9"));
        assertEquals(2,run("f","in","--y","B","--method","pearson"));
        Files.writeString(tmp.resolve("in"),"A\tB\n1\t1\n2\t2\n3\t4\n4\tInfinity\n");
        assertEquals(2,run("g","in","--y","B","--method","pearson"));
    }
}
