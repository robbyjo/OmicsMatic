/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SelscanOriginalTest {
    @TempDir Path root;
    private static final String ROW="rs1\t101\t1.0\t0.2\t0.3\t0.4\t0.2\t0.176091";

    @Test void allHelpRoutesDescribeTheActualPrograms() {
        var bytes=new ByteArrayOutputStream();
        try (var out=new PrintStream(bytes)) {
            assertEquals(0,SelscanOriginal.run(new String[]{"--help"},out,out));
            assertTrue(bytes.toString().contains("norm v1.3.0"));
            assertTrue(bytes.toString().contains("xpehh-original"));
            assertTrue(bytes.toString().contains("--vcf-ref"));
            assertEquals(2,SelscanOriginal.run(new String[]{"unknown"},out,out));
        }
    }

    @Test void missingOriginalCreatesActionableSkipWithoutScoreTables() throws Exception {
        var bytes=new ByteArrayOutputStream();Path dest=root.resolve("result");
        try (var output=new PrintStream(bytes)) {
            assertEquals(3,SelscanOriginal.run(new String[]{"xpehh-original","--exe",root.resolve("absent").toString(),
                    "--out",dest.toString(),"--vcf","unused"},output,output));
        }
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(dest.resolve("xpehh.tsv")));
    }

    @Test void isolatesGzipInputsAndPreservesAllFields() throws Exception {
        Path source=root.resolve("input.gz"),copy=root.resolve("copy");
        try (var out=new GZIPOutputStream(Files.newOutputStream(source))) {
            out.write((SelscanOriginal.HEADER+"\n"+ROW+"\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        assertEquals(1,SelscanOriginal.validateScores(source,false,copy));
        assertEquals(SelscanOriginal.HEADER+"\n"+ROW+"\n",Files.readString(copy));
    }

    @Test void rejectsOutOfOrderOrTruncatedScores() throws Exception {
        Path file=root.resolve("scores");
        Files.writeString(file,SelscanOriginal.HEADER+"\n"+ROW+"\n"+ROW.replace("101","99")+"\n");
        assertThrows(IOException.class,()->SelscanOriginal.validateScores(file,false,null));
        Files.writeString(file,SelscanOriginal.HEADER+"\nrs1 1 0.0\n");
        assertThrows(IOException.class,()->SelscanOriginal.validateScores(file,false,null));
    }

    @Test void preservesOriginalUndefinedNormalizedScoresAndSignedTails() throws Exception {
        Path file=root.resolve("normalized");
        String header=SelscanOriginal.HEADER+"\tnormxpehh\tcrit\n";
        Files.writeString(file,header+ROW+"\t-nan\t0\n"+ROW+"\t-1.#IND\t0\n"+ROW+"\t-2.1\t-1\n");
        assertEquals(3,SelscanOriginal.validateScores(file,true,null));
        Files.writeString(file,header+ROW+"\t1.1\t4\n");
        assertThrows(IOException.class,()->SelscanOriginal.validateScores(file,true,null));
    }
}
