/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class BoneEnrichmentCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, BoneEnrichmentCli.run(options.toArray(String[]::new),log,log), bytes::toString);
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

    private Path calc(int rc,String op,String q,String t) throws Exception {
        Path queries=Files.writeString(dir.resolve("q"),"group\tgene\n"+q);
        Path sets=Files.writeString(dir.resolve("t"),"term\tgene\n"+t);
        Path genes=Files.writeString(dir.resolve("u"),"gene\n1\n2\n3\n4\n5\n6\n7\n8\n9\n10\n11\n12\n");
        return check(rc,op,"--queries",queries.toString(),"--terms",sets.toString(),"--universe",genes.toString());
    }

    @Test void separateBonferroniFamilies() throws Exception {
        var out=calc(0,"ritan","A\t1\nA\t2\nB\t1\n","T\t1\nT\t2\nT\t2\nU\t11\n");
        var lines=Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(5,lines.size());
        String[] first=lines.get(1).split("\t");
        assertEquals("1;2",first[6]);
        assertEquals(1.0/66,Double.parseDouble(first[7]),1e-12);
        assertEquals(4.0/66,Double.parseDouble(first[9]),1e-12);
        assertEquals(1.0,Double.parseDouble(lines.get(3).split("\t")[7]));
    }

    private static final String TABLE =
            "T\t1\nT\t2\nT\t3\nT\t4\nT\t5\nT\t6\nT\t7\nT\t8\nT\t9\nT\t10\nT\t15\nU\t11\nV\t12\n";

    @Test void mappedBeforeBackgroundAndUndefinedQ() throws Exception {
        var out=calc(0,"reactome","A\t15\nA\t19\nA\t2\nA\t11\n",TABLE);
        var lines=Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(2,lines.size());
        assertTrue(lines.get(1).startsWith("A\tT\t1\t3\t10\t12\t2\t"));
        assertEquals("NA",lines.get(1).split("\t")[10]);
        assertEquals(3,Files.readAllLines(out.resolve("unmatched.tsv")).size());
    }

    @Test void noEligiblePathways() throws Exception {
        var out=calc(0,"reactome","A\t11\n",TABLE);
        assertEquals(1,Files.readAllLines(out.resolve("results.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No mapped pathways"));
    }
    @Test void repeatedQuery() throws Exception { calc(2,"ritan","A\t1\nA\t1\n",TABLE); }
    @Test void unavailable() throws Exception { check(3,"ritan","--queries",dir.resolve("missing").toString()); }
}
