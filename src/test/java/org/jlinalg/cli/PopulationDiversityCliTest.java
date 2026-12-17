/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class PopulationDiversityCliTest {
    @TempDir Path dir;
    static final String HEAD = "window\tsite\tX:a\tY:a\tX:b\tY:b\n";
    static final String COUNT = "window\tsite\tX\tY\n";
    static final String SPLIT = HEAD + "w\t1\t0\t1\t0\t1\n";
    private Path run(int expected, String mode, String text, String... flags) throws IOException {
        Path input = dir.resolve("input"), output = dir.resolve("out");
        if (text != null) Files.writeString(input,text);
        var args = new ArrayList<>(List.of(mode,"--input",input.toString(),"--out",output.toString()));
        args.addAll(List.of(flags));
        var buf = new ByteArrayOutputStream();
        try (var s = new PrintStream(buf)) {
            assertEquals(expected,PopulationDiversityCli.run(args.toArray(String[]::new),s,s),buf::toString);
        }
        if (expected != 0) {
            assertTrue(buf.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(output.resolve("pairs.tsv")));
            assertFalse(Files.exists(output.resolve("populations.tsv")));
        }
        return output;
    }
    static String[] pair(Path out) throws IOException {
        return Files.readAllLines(out.resolve("pairs.tsv")).get(1).split("\t");
    }

    @Test void help() { assertEquals(0,PopulationDiversityCli.run(new String[]{"--help"},System.out,System.err)); }
    @Test void missing() throws IOException { run(3,"windows",null); }
    @Test void badMode() throws IOException { run(2,"other",SPLIT); }
    @Test void coverageLimit() throws IOException { run(2,"windows",SPLIT,"--min-data","1.01"); }
    @Test void siteLimit() throws IOException { run(2,"counts",COUNT,"--min-sites","0"); }

    @Test void fixedDifference() throws IOException {
        var x = pair(run(0,"windows",SPLIT));
        assertEquals("4",x[4]);
        assertEquals("1.0",x[6]);
        assertEquals("6",x[7]);
        assertEquals(2.0/3,Double.parseDouble(x[9]),1e-15);
        assertEquals("1.0",x[11]);
    }
    @Test void negativeFstIsRetained() throws IOException {
        var x = pair(run(0,"counts",COUNT + "w\t1\t1,1,0,0\t1,1,0,0\n"));
        assertEquals(-0.5,Double.parseDouble(x[11]),1e-15);
    }
    @Test void pairSpecificDenominators() throws IOException {
        var x = pair(run(0,"windows",HEAD + "w\t1\t0\t1\t1\t0\nw\t2\t.\t0\t0\t0\n"));
        assertEquals(0.375,Double.parseDouble(x[6]),1e-15);
    }
    @Test void diagonalIsInCoverageDenominator() throws IOException {
        var x = pair(run(0,"windows",SPLIT,"--min-data","0.51"));
        assertEquals("1.0",x[6]);
        assertEquals("NA",x[11]);
    }
    @Test void thresholdEqual() throws IOException {
        assertEquals("1.0",pair(run(0,"windows",SPLIT,"--min-data","0.5"))[11]);
    }
    @Test void noOverlap() throws IOException {
        var out = run(0,"windows",HEAD + "w\t1\t0\t.\t1\t.\nw\t2\t.\t1\t.\t1\n");
        assertEquals("NA",pair(out)[6]);
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }
    @Test void singleCopy() throws IOException {
        var out = run(0,"counts",COUNT + "w\t1\t1,0,0,0\t0,1,1,0\n");
        assertEquals("NA",pair(out)[11]);
    }
    @Test void invariant() throws IOException {
        var out = run(0,"counts",COUNT + "w\t1\t4,0,0,0\t5,0,0,0\n");
        assertEquals("NA",pair(out)[11]);
    }
    @Test void independentWindows() throws IOException {
        var path = run(0,"windows",SPLIT + "z\t1\t0\t0\t0\t0\n");
        assertTrue(Files.readAllLines(path.resolve("pairs.tsv")).get(2).endsWith("\tNA"));
    }
    @Test void completeFourCategories() throws IOException {
        var p = run(0,"counts","window\tsite\tX\nw\t1\t1,1,1,1\nw\t2\t4,0,0,0\n");
        assertTrue(Files.readAllLines(p.resolve("populations.tsv")).get(1).endsWith("\t0.5"));
    }
    @ParameterizedTest
    @ValueSource(strings={"", "w\t1\t0\t0\t0\t4\n", "w\t1\t0\t0\t1\n", "w\t1\t0\t0\t.\t-1\n",
            "w\t1\t1\t1\t1\t1\nw\t1\t0\t0\t1\t0\n","w\t1\t0\t0\t0\t0\nq\t2\t0\t0\t0\t0\nw\t2\t0\t0\t0\t0\n"})
    void rejectBadRows(String text) throws IOException { run(2,"windows",HEAD + text); }
    @ParameterizedTest
    @ValueSource(strings={"0,0,0,0","0,1,2","-1,2,3,4","0,.,2,3","999999,2,0,0","1,2,3,4\nw\t2\t1,2,3,3"})
    void rejectBadCounts(String text) throws IOException { run(2,"counts","window\tsite\tX\nw\t1\t"+text+"\n"); }
    @Test void duplicateCopies() throws IOException { run(2,"windows",SPLIT.replace("Y:a","X:a")); }
}
