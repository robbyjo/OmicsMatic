/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RareEffectFitTest {
    @TempDir Path dir;
    private void fixture() throws IOException {
        Files.writeString(dir.resolve("g"),"sample_id\tv\ni8\t0\ni7\t0\ni6\t0\ni5\t0\ni4\t0\ni3\t0\ni2\t1\ni1\t1\n");
        Files.writeString(dir.resolve("v"),"variant\tannotation\tflipped\tPOS\tAllele1\tAllele2\nv\tlof\tTRUE\t1901\tA\tG\n");
        Files.writeString(dir.resolve("n"),"sample_id\tresidual\ni1\t3\ni2\t2\ni3\t-1\ni4\t.5\ni5\t-1\ni6\t-.8\ni7\t.2\ni8\t-2\n");
    }
    private int run(String name) {
        String[] args={"fit","--out",dir.resolve(name).toString(),"--genotypes",dir.resolve("g").toString(),
                "--null",dir.resolve("n").toString(),"--variants",dir.resolve("v").toString(),"--trait","quantitative"};
        return RareEffectFit.run(args,new PrintStream(OutputStream.nullOutputStream()),new PrintStream(OutputStream.nullOutputStream()));
    }
    @Test void joinsBySampleAndReorientsAltWithoutChangingGeneDirection() throws IOException {
        fixture(); assertEquals(0,run("first"));
        var records=Files.readAllLines(dir.resolve("first/effects.tsv"));
        var row=records.get(1).split("\t");
        assertEquals("1901",row[2]); assertEquals("G",row[5]); assertEquals(14,Double.parseDouble(row[8]));
        assertEquals(-2.28771429795133,Double.parseDouble(row[10]),2e-7);
        var h=Files.readAllLines(dir.resolve("first/heritability.tsv")).get(1).split("\t");
        assertTrue(Double.parseDouble(h[4])>0); assertEquals(2,run("first"));
        assertEquals(records,Files.readAllLines(dir.resolve("first/effects.tsv")));
    }
    @Test void missingOrMalformedInputsPublishOnlyDiagnostics() throws IOException {
        assertEquals(3,run("missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.txt")).contains("SKIP3"));
        fixture(); Files.writeString(dir.resolve("g"),"sample_id\tv\ni1\t0\ni1\t1\n");
        assertEquals(2,run("invalid")); assertFalse(Files.exists(dir.resolve("invalid/effects.tsv")));
        assertTrue(Files.readString(dir.resolve("invalid/WARNINGS.txt")).contains("duplicate"));
    }
    @Test void streamingMemoryLimitPublishesFailureWithoutAResult() throws IOException {
        fixture();
        Files.writeString(dir.resolve("g"),"sample_id\tv\n"+"x".repeat(180000)+"\t1\n");
        String[] args={"fit","--out",dir.resolve("bounded").toString(),"--genotypes",dir.resolve("g").toString(),
                "--null",dir.resolve("n").toString(),"--variants",dir.resolve("v").toString(),
                "--trait","quantitative","--max-memory-mib","1"};
        assertEquals(2,RareEffectFit.run(args,System.out,System.err));
        assertFalse(Files.exists(dir.resolve("bounded/effects.tsv")));
        assertTrue(Files.readString(dir.resolve("bounded/WARNINGS.txt")).contains("sparse upstream runtime"));
    }
}
