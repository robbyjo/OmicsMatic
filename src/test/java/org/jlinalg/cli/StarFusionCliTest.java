/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class StarFusionCliTest {
    @TempDir Path tmp;
    static final String H = "#FusionName\tJunctionReadCount\tSpanningFragCount\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\tJunctionReads\tSpanningFrags\n";

    private String input(String file, String value) throws IOException {
        Path p = tmp.resolve(file);
        if (file.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(p))) { out.write(value.getBytes(UTF_8)); }
        } else Files.writeString(p, value);
        return p.toString();
    }
    private int run(String operation, String out, String... options) {
        var args = new ArrayList<>(List.of(operation, "--out", tmp.resolve(out).toString()));
        args.addAll(List.of(options));
        return StarFusionCli.run(args.toArray(String[]::new), System.out, System.err);
    }
    private List<String> table(String out) throws IOException {
        return Files.readAllLines(tmp.resolve(out).resolve("predictions.tsv"));
    }
    private static String row(String gene, String j, String s) {
        return gene+"--B\t1\t1\t"+gene+"\tchr1:10:+\tB\tchr2:20:-\t"+j+"\t"+s+"\n";
    }

    @Test void junctionSuffixesDuplicateEvidenceAndAmbiguityAreAllocatedTogether() throws IOException {
        String p = input("reads.gz", H + row("A", "shared/1,shared/2,a/1", "shared") + row("C", ".", "shared,c"));
        assertEquals(0, run("assign","assigned","--predictions",p));
        List<String> rows = table("assigned");
        assertEquals("est_J", rows.get(0).split("\t")[3]);
        assertArrayEquals(new String[]{"1.50","0.00"}, Arrays.copyOfRange(rows.get(1).split("\t"), 3, 5));
        assertArrayEquals(new String[]{"0.00","1.50"}, Arrays.copyOfRange(rows.get(2).split("\t"), 3, 5));
        assertEquals(0, run("assign","again","--predictions",tmp.resolve("assigned/predictions.tsv").toString()));
        assertEquals(rows, table("again"));
    }

    @Test void nonuniformAmbiguityAndRowsWithoutEvidence() throws IOException {
        String p = input("p", H + row("A","a/1,b/1,c/1,shared/2",".") + row("C",".","d,shared") + row("E",".","."));
        assertEquals(0,run("assign","fit","--predictions",p));
        List<String> rows = table("fit");
        assertEquals("3.75",rows.get(1).split("\t")[3]);
        assertEquals("1.25",rows.get(2).split("\t")[4]);
        assertEquals("0.00",rows.get(3).split("\t")[3]);
        assertEquals("0.00",rows.get(3).split("\t")[4]);
        assertEquals(0,run("assign","empty","--predictions",input("header",H)));
        assertEquals(1,table("empty").size());
    }

    @Test void ffpmRoundsComponentsBeforeAdditionAndUsesFinalStarRecord() throws IOException {
        String p = input("calls","#FusionName\test_J\test_S\tannotation\nA--B\t1\t1\t[\"custom\"]\n");
        String j = input("junctions.gz","header\n# Nreads 123 Nchimeric 2\n# Nreads 60000000 Nchimeric 7\n");
        assertEquals(0,run("ffpm","norm","--predictions",p,"--junctions",j));
        assertEquals("A--B\t1\t1\t[\"custom\"]\t0.0334",table("norm").get(1));
        String first = tmp.resolve("norm/predictions.tsv").toString();
        assertEquals(0,run("ffpm","twice","--predictions",first,"--total-fragments","60000000"));
        assertEquals(table("norm"),table("twice"));
        assertEquals(2,run("ffpm","conflict","--predictions",p,"--total-fragments","3","--junctions",j));
        assertEquals(2,run("ffpm","nofooter","--predictions",p,"--junctions",input("nofooter.txt","# Nreads 20\ntrailing\n")));
    }

    @Test void inclusiveFilteringPreservesTheInputRows() throws IOException {
        String p=input("ffpm","#FusionName\tFFPM\nA--B\t0.0999\nC--D\t0.10\nC--D\t0.2\n");
        assertEquals(0,run("filter-ffpm","passes","--predictions",p));
        assertEquals(List.of("#FusionName\tFFPM","C--D\t0.10","C--D\t0.2"),table("passes"));
        assertEquals(0,run("filter-ffpm","zero","--predictions",p,"--min-ffpm","0"));
        assertEquals(4,table("zero").size());
    }

    @Test void missingAndInvalidInputsPublishOnlyDiagnostics() throws IOException {
        String p=input("dupes",H+row("A",".","r")+row("A","r/1","."));
        assertEquals(2,run("assign","dupes-out","--predictions",p));
        assertFalse(Files.exists(tmp.resolve("dupes-out/predictions.tsv")));
        assertTrue(Files.readString(tmp.resolve("dupes-out/WARNINGS.md")).contains("duplicate"));
        assertEquals(3,run("ffpm","missing","--predictions",tmp.resolve("absent").toString(),"--total-fragments","12"));
        assertTrue(Files.readString(tmp.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        String bad=input("bad","#FusionName\test_J\test_S\nA--B\tNaN\t0\n");
        assertEquals(2,run("ffpm","bad-out","--predictions",bad,"--total-fragments","12"));
        assertFalse(Files.exists(tmp.resolve("bad-out/predictions.tsv")));
    }
}
