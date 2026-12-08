/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LcvCliTest {
    @TempDir Path dir;
    private int run(String... args) {
        var log=new PrintStream(new ByteArrayOutputStream());
        return LcvCli.run(args,log,log);
    }
    @Test void harmonizeComplementsSwapsAndDropsAmbiguousSites() throws Exception {
        Path a=dir.resolve("a.tsv"),b=dir.resolve("b.tsv"),ld=dir.resolve("ld.tsv"),out=dir.resolve("result");
        Files.writeString(ld,"SNP\tCHR\tBP\tL2\nd\t1\t4\t1\nc\t1\t3\t2\nb\t1\t2\t3\na\t1\t1\t4\ne\t6\t30\t5\n");
        Files.writeString(a,"SNP\tA1\tA2\tZ\na\tA\tC\t5\nb\tG\tT\t3\nc\tA\tT\t1\nd\tA\tC\t9\ne\tA\tC\t1\n");
        Files.writeString(b,"SNP\tA1\tA2\tZ\na\tG\tT\t2\nb\tC\tA\t4\nc\tT\tA\t3\nd\tA\tG\t9\ne\tA\tC\t1\n");
        assertEquals(0,run("harmonize","--ld",ld.toString(),"--trait1",a.toString(),"--trait2",b.toString(),
                "--exclude-region","6:30-30","--out",out.toString()));
        var p=LcvInput.read(out.resolve("aligned.tsv"));
        assertArrayEquals(new double[]{-2,4},p.second);
        assertArrayEquals(new double[]{5,3},p.first);
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("c\tpalindromic"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Retained 2 of 5"));
    }
    @Test void readsQuotedRHeadersAllelesAndIdentifiersFromGzip() throws Exception {
        Path a=dir.resolve("r-export.tsv.gz"),b=dir.resolve("plain.tsv"),ld=dir.resolve("reference.tsv"),out=dir.resolve("fit");
        try(var stream=new java.util.zip.GZIPOutputStream(Files.newOutputStream(a))) {
            stream.write(("\uFEFF\"SNP\"\t\"A1\"\t\"A2\"\t\"Z\"\n\"rsA\"\t\"A\"\t\"C\"\t2\n"+
                    "\"rs\"\"B\"\t\"G\"\t\"T\"\t3\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Files.writeString(b,"SNP\tA1\tA2\tZ\nrsA\tC\tA\t4\n\"rs\"\"B\"\tG\tT\t5\n");
        Files.writeString(ld,"CHR\tBP\tSNP\tL2\n1\t3\trsA\t4\n1\t7\t\"rs\"\"B\"\t9\n");
        assertEquals(0,run("harmonize","--ld",ld.toString(),"--trait1",a.toString(),"--trait2",b.toString(),"--out",out.toString()));
        var panel=LcvInput.read(out.resolve("aligned.tsv"));
        assertArrayEquals(new double[]{-4,5},panel.second);
    }
    @Test void failedOrSkippedFitProducesActionableBundle() throws Exception {
        Path p=dir.resolve("bad.tsv"),bad=dir.resolve("invalid"),missing=dir.resolve("missing");
        Files.writeString(p,"SNP\tCHR\tBP\tL2\tZ1\tZ2\na\t2\t1\t2\t1\t1\nb\t1\t1\t1\t2\t2\n");
        assertEquals(2,run("fit","--input",p.toString(),"--out",bad.toString()));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("Sort by genomic"));
        assertFalse(Files.exists(bad.resolve("result.tsv")));
        assertEquals(3,run("fit","--input",dir.resolve("absent").toString(),"--out",missing.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("Restore"));
    }
}
