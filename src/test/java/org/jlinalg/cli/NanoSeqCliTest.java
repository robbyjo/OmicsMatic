/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.*;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class NanoSeqCliTest {
    @TempDir Path temp;

    int run(String... args) {
        return NanoSeqCli.run(args,new PrintStream(OutputStream.nullOutputStream()),new PrintStream(OutputStream.nullOutputStream()));
    }

    @Test void partitionOrderAndNegativeResultsArePreserved() throws Exception {
        Files.writeString(temp.resolve("z.var"),"# first\nPyrVsMask\tTTT\t0\t5\nCoverage\t5\n");
        Files.writeString(temp.resolve("a.var"),"PyrVsMask\tACA\t0\t9\nCoverage\t9\n");
        Files.writeString(temp.resolve("empty.var"),"");
        Path manifest=Files.writeString(temp.resolve("parts"),"z.var\nempty.var\na.var\n");
        Path out=temp.resolve("output");
        assertEquals(0,run("collect-calls","--calls",manifest.toString(),"--out",out.toString()));
        assertEquals("pyrcontext,ismasked,count\nTTT,0,5\nACA,0,9\n",Files.readString(out.resolve("pyrvsmask.csv")));
        assertEquals("count\n5\n9\n",Files.readString(out.resolve("coverage.csv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("no substitutions"));
        assertEquals(2,run("collect-calls","--calls",manifest.toString(),"--out",out.toString()));
    }

    @Test void brokenManifestOrPartitionCannotPublishPartialTables() throws Exception {
        Path file=Files.writeString(temp.resolve("part"),"PyrVsMask\tACA\t0\t1\n");
        Path manifest=Files.writeString(temp.resolve("parts"),"part\n");
        Path out=temp.resolve("truncated");
        assertEquals(2,run("collect-calls","--calls",manifest.toString(),"--out",out.toString()));
        assertFalse(Files.exists(out.resolve("pyrvsmask.csv")));
        Files.writeString(file,"Coverage\t1\n"); Files.writeString(manifest,"part\npart\n");
        assertEquals(2,run("collect-calls","--calls",manifest.toString(),"--out",temp.resolve("dup").toString()));
        Files.writeString(manifest,"part\nabsent\n");
        Path missing=temp.resolve("missing");
        assertEquals(3,run("collect-calls","--calls",manifest.toString(),"--out",missing.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(missing.resolve("coverage.csv")));
    }

    @Test void missingRuntimeAndUnsupportedNumericOptionsHaveDifferentOutcomes() throws Exception {
        Path sites=temp.resolve("negative sites.bed.gz");
        try (var gzip=new GZIPOutputStream(Files.newOutputStream(sites))) { gzip.write("# no sites\n".getBytes()); }
        Path empty=Files.createDirectory(temp.resolve("empty bin"));
        Path out=temp.resolve("missing tool");
        assertEquals(3,run("call-substitutions-original","--sites",sites.toString(),"--runtime-dir",empty.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("variantcaller"));
        Path parameters=Files.writeString(temp.resolve("params"),"-Q\t30\n");
        Path bad=temp.resolve("wrong flag");
        assertEquals(2,run("call-substitutions-original","--sites",sites.toString(),"--parameters",parameters.toString(),
                "--runtime-dir",empty.toString(),"--out",bad.toString()));
        assertFalse(Files.exists(bad.resolve("variants.var")));
    }
}
