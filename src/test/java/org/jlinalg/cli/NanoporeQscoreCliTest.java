/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class NanoporeQscoreCliTest {
    @TempDir Path dir;
    static final String HEADER = "sequence_length_template\tread_id\tmean_qscore_template\tpasses_filtering\n";
    static final String RECORDS = "2\ta\t7.0000\tFalse\n1\tb\t7.000000000000000001\tTrue\n1\tc\t6.9\tTrue\n";
    int run(String name, String comparison, String... extra) {
        var args = new ArrayList<>(List.of("--summary",dir.resolve("summary.gz").toString(),"--out",dir.resolve(name).toString(),
                "--min-q","7","--comparison",comparison));
        args.addAll(List.of(extra));
        return NanoporeQscoreCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    void summary(String rows) throws IOException {
        try (var out = new GZIPOutputStream(Files.newOutputStream(dir.resolve("summary.gz")))) {
            out.write((HEADER + rows).getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
    }
    @Test void sourceScoreAndBoundaryWithReorderedFastqShards() throws Exception {
        summary(RECORDS);
        Files.writeString(dir.resolve("first.fq"),"@c\nA\n+\nI\n@b note\nC\n+\n#\n");
        Files.writeString(dir.resolve("second.fq"),"@a\nAC\n+\n!!\n");
        Files.writeString(dir.resolve("paths"),"first.fq\nsecond.fq\n");
        assertEquals(0,run("ge","ge","--fastq-list",dir.resolve("paths").toString()));
        assertEquals(HEADER + "2\ta\t7.0000\tFalse\n1\tb\t7.000000000000000001\tTrue\n", Files.readString(dir.resolve("ge/selected.tsv")));
        try (var in = new GZIPInputStream(Files.newInputStream(dir.resolve("ge/selected.fastq.gz")))) {
            assertEquals("@b note\nC\n+\n#\n@a\nAC\n+\n!!\n", new String(in.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8));
        }
        assertTrue(Files.readString(dir.resolve("ge/counts.tsv")).endsWith("3\t2\t1\t3\t1\t1\t3\t2\n"));
        assertEquals(0,run("gt","gt","--fastq",dir.resolve("first.fq").toString(),"--fastq-coverage","subset"));
        assertTrue(Files.readString(dir.resolve("gt/counts.tsv")).endsWith("3\t1\t2\t1\t3\t1\t2\t1\n"));
    }
    @Test void invalidOrIncompleteJoinPublishesNoPartialResult() throws Exception {
        Path fq = dir.resolve("reads.fq");
        summary(RECORDS);
        for (var body : List.of("@b\nC\n+\n!\n","@b\nG\n+\n!\n@b\nG\n+\n!\n","@absent\nG\n+\n!\n","@b\nGG\n+\n!!\n")) {
            Files.writeString(fq,body);
            assertEquals(2,run("invalid","ge","--fastq",fq.toString()));
            assertFalse(Files.exists(dir.resolve("invalid")));
        }
        for (var rows : List.of(RECORDS + "0\ta\t8\tTrue\n","0\ta\tNaN\tTrue\n","x\ta\t4\tTrue\n")) {
            summary(rows);
            assertEquals(2,run("invalid","gt"));
            assertFalse(Files.exists(dir.resolve("invalid")));
        }
    }
}
