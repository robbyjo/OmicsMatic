/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.junit.jupiter.api.io.TempDir;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class LeehomOriginalTest {
    @TempDir Path temp;

    @Test void skipHasActionAndWrongThresholdInputFails() throws Exception {
        Path read=temp.resolve("r1.fq");
        Files.writeString(read,"@a\nAAAA\n+\nIIII\n");
        Path output=temp.resolve("missing");
        var msg=new ByteArrayOutputStream();
        try (var stream=new PrintStream(msg)) {
            assertEquals(3,LeehomOriginal.run(new String[]{"--r1",read.toString(),"--runtime",temp.toString(),
                    "--revision","p071","--out",output.toString()},stream,stream));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("install_runtime.sh"));
            assertEquals(2,LeehomOriginal.run(new String[]{"--r1",read.toString(),"--min-overlap","11",
                    "--out",temp.resolve("unpaired").toString()},stream,stream));
            assertEquals(2,LeehomOriginal.run(new String[]{"--r1",read.toString(),"--revision","bad",
                    "--out",temp.resolve("bad").toString()},stream,stream));
        }
    }

    @ParameterizedTest @ValueSource(booleans={false,true})
    void filterUsesBothPostKeyLengthsAndKeepsConsensusUnchanged(boolean multi) throws Exception {
        Path a=temp.resolve("a.fq"), b=temp.resolve("b.fq");
        String left="@x/1\nAACCCCCC\n+\nIIIIIIII\n@y/1\nAACCCCCC\n+\nIIIIIIII\n";
        Files.writeString(a,left);
        Files.writeString(b,left.replace("/1","/2").replace("AACCCCCC","AAGGGGGG"));
        String suffix=multi?"/1":"";
        String x="@x"+suffix+"\nCCCCCCCC\n+\nIIIIIIII\n",y="@y"+suffix+"\nCCCCCCCCC\n+\nIIIIIIIII\n";
        try(var out=new GZIPOutputStream(Files.newOutputStream(temp.resolve("reads.fq.gz")))) {
            out.write((y+x).getBytes(java.nio.charset.StandardCharsets.US_ASCII));
        }
        LeehomOriginalSelection.filter(Map.of("r1",a,"r2",b),temp,LeehomKernel.fromOptions(Map.of("key1","AA")),
                new LeehomProcess.Selection(true,4,8),multi,new ArrayList<>());
        try(var in=new GZIPInputStream(Files.newInputStream(temp.resolve("eligible-merged.fq.gz")))) {
            assertEquals(x,new String(in.readAllBytes(),java.nio.charset.StandardCharsets.US_ASCII));
        }
        assertEquals("4\t8\t2\t1\t1\t0\t0",Files.readAllLines(temp.resolve("study-filter.tsv")).get(1));
        assertFalse(Files.exists(temp.resolve(".study-input.sqlite")));
    }

    @Test void unverifiedExecutableIsSkipped() throws Exception {
        Path read=temp.resolve("r.fq"), exe=Path.of(System.getProperty("java.home"),"bin",
                System.getProperty("os.name").startsWith("Windows")?"java.exe":"java");
        Files.writeString(read,"@a\nAAAA\n+\nIIII\n");
        var dest=temp.resolve("bad-digest");
        assertEquals(3,LeehomOriginal.run(List.of("--r1",read.toString(),"--executable",exe.toString(),
                "--executable-sha256","00","--out",dest.toString()).toArray(String[]::new),System.out,System.err));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("checksum"));
        assertFalse(Files.exists(dest.resolve("reads.fq.gz")));
    }
}
