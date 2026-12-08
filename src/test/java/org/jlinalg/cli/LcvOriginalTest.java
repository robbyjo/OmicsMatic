package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LcvOriginalTest {
    @TempDir Path dir;
    private int run(String... args) {
        try (var out=new PrintStream(OutputStream.nullOutputStream())) {
            return LcvOriginal.run(args,out,out);
        }
    }
    @Test void printsInputContractAndSource() {
        var bytes=new ByteArrayOutputStream();
        try(var out=new PrintStream(bytes)) {assertEquals(0,LcvOriginal.run(new String[]{"--help"},out,out));}
        for(String detail:List.of("CHR BP SNP L2 Z1 Z2","--cross-intercept","1/n1",LcvOriginal.PIN))
            assertTrue(bytes.toString().contains(detail));
    }
    @Test void explainsMissingAndUnqualifiedSources() throws Exception {
        Path input=Files.writeString(dir.resolve("input.tsv"),"CHR\tBP\tSNP\tL2\tZ1\tZ2\n");
        Path absent=dir.resolve("absent"),unknown=dir.resolve("unknown"),source=Files.createDirectory(dir.resolve("R"));
        assertEquals(3,run("--input",input.toString(),"--source",source.toString(),"--out",absent.toString()));
        assertTrue(Files.readString(absent.resolve("WARNINGS.md")).contains("--source"));
        Files.writeString(source.resolve("RunLCV.R"),"stop('unqualified')\n");
        Files.writeString(source.resolve("MomentFunctions.R"),"stop('unqualified')\n");
        assertEquals(3,run("--input",input.toString(),"--source",source.toString(),"--out",unknown.toString()));
        assertTrue(Files.readString(unknown.resolve("WARNINGS.md")).contains("Source digest differs"));
        assertFalse(Files.exists(unknown.resolve("result.tsv")));
    }
    @Test void invalidNumericalSettingsFailBeforeRuntimeResolution() throws Exception {
        for(String[] arg:new String[][]{{"--blocks","2"},{"--sig-threshold","0"},{"--n2","-1"},{"--cross-intercept","guess"}}) {
            var p=dir.resolve(arg[0].substring(2));
            assertEquals(2,run(arg[0],arg[1],"--out",p.toString()));
            assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(p.resolve("result.tsv")));
        }
    }
    @Test void missingInputIdentifiesRestoreAction() throws Exception {
        Path out=dir.resolve("missing");
        assertEquals(3,run("--input",dir.resolve("gone").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("harmonized SNP"));
    }
}
