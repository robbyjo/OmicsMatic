/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import static org.junit.jupiter.api.Assertions.*;

class ReadHapsCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream err = new ByteArrayOutputStream();
    private final ByteArrayOutputStream out = new ByteArrayOutputStream();
    private final List<String> warnings = new ArrayList<>();

    private int invoke(String... args) {
        err.reset();
        out.reset();
        return ReadHapsCli.run(args,new PrintStream(out),new PrintStream(err));
    }

    @Test void helpAndOptions() {
        assertEquals(0,invoke("--help"));
        for (String s : List.of("--markers","--npairs","--freemix-percent","FAIL2","SKIP3","NO_RESULT"))
            assertTrue(out.toString().contains(s));
        assertEquals(2,invoke("--input","a","--input","b"));
        assertEquals(2,invoke("--cigarlen","2"));
        assertEquals(2,invoke("--out",dir.toString()));
    }

    @Test void distinguishSkippedAndMalformed() throws IOException {
        String path = dir.resolve("missing.bam").toString();
        Path target = dir.resolve("skipped");
        assertEquals(3,invoke("--input",path,"--out",target.toString()));
        assertTrue(err.toString().contains("SKIP3"));
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("SKIP3"));
        assertEquals(2,invoke("--input",path,"--out",target.toString()));
        assertFalse(Files.exists(target.resolve("pairs.tsv")));
        assertEquals(2,invoke("--input",path,"--error","1.1","--out",dir.resolve("failed").toString()));
        assertTrue(err.toString().contains("FAIL2"));
    }

    private ReadHapsSummary measured(int n) {
        var s = new ReadHapsSummary();
        for (int i=0;i<n;i++)
            s.add(new ReadHapsPairs.Pair("x","y",2,i==0 ? 2 : 0,0,true));
        return s;
    }

    @ParameterizedTest
    @CsvSource({"0,0,0.002,CONTAMINATION","500,0,0.002,CONTAMINATION","501,501,0.002,READ_PAIR_COUNT",
            "501,500,0.002,-","1,10000,0.1,CONTAMINATION"})
    void strictComparisons(int n, int minimum, float limit, String reason) throws IOException {
        var s = measured(n);
        Path p = dir.resolve("summary.tsv");
        assertEquals(n==0 ? "no_result" : "completed",s.write(p,minimum,limit,warnings));
        assertTrue(Files.readString(p).endsWith("\t"+reason+"\n"));
        if (n==0) {
            assertTrue(Files.readString(p).contains("\tNaN\tNaN\tNaN\tFAIL\t"));
            assertTrue(warnings.get(0).startsWith("NO_RESULT"));
        } else assertEquals(reason.equals("-"),warnings.isEmpty());
    }

    @ParameterizedTest
    @CsvSource({"0,1,BELOW_1_PERCENT","0.999,1,BELOW_1_PERCENT","1.0,500,REVIEW_BOUNDARY",
            "1.00001,0,NO_RESULT","1.5,500,AT_OR_ABOVE_0.2_PERCENT","4.999,501,BELOW_0.2_PERCENT",
            "5,501,HIGH_FREEMIX","100,1,HIGH_FREEMIX"})
    void separateStudyCheck(String percent, int n, String expected) throws IOException {
        Path p = dir.resolve("study.tsv");
        measured(n).study(p,percent,warnings);
        assertTrue(Files.readString(p).endsWith("\t"+expected+"\n"));
    }

    @Test void invalidPercentAndFloatFormatting() {
        for (String percent : List.of("5%","-1","NaN","100.01","1e2"))
            assertThrows(IOException.class,()->measured(1).study(dir.resolve("bad"),percent,warnings));
        assertEquals("1.98702e-05",ReadHapsSummary.display((float)(18.0/905879)));
        assertEquals("0.0001",ReadHapsSummary.display(.0001f));
        assertEquals("0.333333",ReadHapsSummary.display(1f/3));
    }

    @Test void aggregateOnlyExpiredRows() throws IOException {
        var s = new ReadHapsSummary();
        s.add(new ReadHapsPairs.Pair("a","b",3,1,1,true));
        s.add(new ReadHapsPairs.Pair("a","c",0,2,0,true));
        s.add(new ReadHapsPairs.Pair("b","c",1,2,3,false));
        Path file = dir.resolve("summary.tsv");
        s.write(file,0,.002f,warnings);
        assertTrue(Files.readString(file).endsWith("\n2\t1\t0\t0\t0.1\t0.5\tPASS\t-\n"));
        assertTrue(warnings.get(0).startsWith("TAIL"));
    }
}
