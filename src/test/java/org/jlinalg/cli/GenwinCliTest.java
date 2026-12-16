/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GenwinCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, GenwinCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private Path calc(int rc,String data,String cuts) throws Exception {
        Path track=Files.writeString(dir.resolve("x"),"position\tscore\n"+data);
        Path bp=Files.writeString(dir.resolve("bp"),"position\n"+cuts);
        return check(rc,"summarize","--input",track.toString(),"--breaks",bp.toString());
    }
    @Test void includesSharedBoundaries() throws Exception {
        Path d=calc(0,"1\t1\n2\t2\n3\t3\n4\t4\n","2\n3\n");
        var rows=Files.readAllLines(d.resolve("windows.tsv"));
        assertEquals(4,rows.size());
        assertEquals("2.0\t3.0\t2\t2.5\t0.0",rows.get(2));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("boundary"));
    }
    @Test void emptyWindowsAreExplicit() throws Exception {
        Path d=calc(0,"1\t3\n4\t4\n","2\n3\n");
        assertTrue(Files.readString(d.resolve("windows.tsv")).contains("\t0\tNaN\tNaN"));
    }
    @Test void unsorted() throws Exception {calc(2,"1\t4\n1\t1\n","1\n2\n");}
    @Test void noVariance() throws Exception {calc(2,"1\t4\n3\t4\n","1\n2\n");}
    @Test void missing() throws Exception {check(3,"fit","--input",dir.resolve("missing").toString());}
}
