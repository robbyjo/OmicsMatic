/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MethylDackelOriginalTest {
    @TempDir Path dir;
    private Path text(String name,String contents) throws IOException {
        Path out=dir.resolve(name);Files.writeString(out,contents);return out;
    }
    private int run(String name,String exe) throws IOException {
        Path ref=text("ref.fa",">chr1\nACGT\n");text("ref.fa.fai","chr1\t4\t6\t4\t5\n");
        Path calls=text("input.bg","chr1\t1\t2\t100\t1\t0\n");
        try(var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            return MethylDackelOriginal.run("original-merge-context",new String[]{"--reference",ref.toString(),"--calls",calls.toString(),
                "--executable",exe,"--out",dir.resolve(name).toString()},quiet,quiet);
        }
    }
    @Test void missingExecutableSkipsAndExplainsHowToRestoreIt() throws IOException {
        assertEquals(3,run("skip",dir.resolve("unavailable").toString()));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("--executable"));
        assertFalse(Files.exists(dir.resolve("skip/merged.bedGraph")));
    }
    @Test void aDifferentExecutableCannotBeMistakenForTheOriginal() throws IOException {
        String launcher=System.getProperty("os.name").startsWith("Windows")?"java.exe":"java";
        assertEquals(3,run("other",Path.of(System.getProperty("java.home"),"bin",launcher).toString()));
        assertTrue(Files.readString(dir.resolve("other/WARNINGS.md")).contains("Expected original MethylDackel 0.5.2"));
    }
    @Test void historicalHexMaskRemainsLiteralAndRecommendsTheEffectiveDecimal() throws IOException {
        var args=new ArrayList<String>(); var warnings=new ArrayList<String>();
        MethylDackelOriginal.readOptions(Map.of("ignore-flags","0xD00","require-flags","64"),Map.of(),args,warnings);
        assertEquals(List.of("-F","0xD00","-R","64"),args);
        assertEquals(1,warnings.size());assertTrue(warnings.get(0).contains("decimal 3328"));
    }
    @Test void validatesPlainCallInputBeforeTheUnmodifiedCParser() throws IOException {
        Map<String,Integer> chr=Map.of("chr1",8,"chr2",5);
        Path staged=dir.resolve("staged.bg");
        Path input=text("calls.bg","track type=\"bedGraph\"\nchr1\t1\t2\t33\t1\t2\nchr2\t0\t1\t0\t0\t1\n");
        MethylDackelOriginal.validateCalls(input,staged,chr);
        assertEquals(List.of("chr1\t1\t2\t33\t1\t2","chr2\t0\t1\t0\t0\t1"),Files.readAllLines(staged));
        for(String content:List.of("chr1\t1\t3\t50\t1\t1\n","chr3\t0\t1\t0\t0\t1\n",
                "chr1\t3\t4\t50\t1\t1\nchr1\t1\t2\t100\t1\t0\n","chr1\t2\t3\t101\t1\t0\n",
                "chr1\t2\t3\t0\t0\t0\n","chr1\t1\t2\t50\n"))
            assertThrows(IOException.class,()->MethylDackelOriginal.validateCalls(text("invalid.bg",content),staged,chr));
    }
}
