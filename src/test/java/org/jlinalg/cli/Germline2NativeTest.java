/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Germline2NativeTest {
    @TempDir Path temp;
    private static final long HALF = 0x5555555555555555L;
    private static final long QUARTER = 0x3333333333333333L;
    private static final long[] MATCH = {0, -1, 0, HALF};
    private static final long[] DISTINCT = {0, -1, QUARTER, HALF};

    private void panel(long[][] words, int tail) throws IOException {
        Files.writeString(temp.resolve("sample"),"ID_1 ID_2 missing\n0 0 0\nfam A 0\nfam B 0\n");
        Files.writeString(temp.resolve("map"),"position rate cM\n1 0 0\n10001 0 100\n");
        try (var out=Files.newBufferedWriter(temp.resolve("haps"))) {
            for (int i=0; i<64*words.length+tail; i++) {
                long[] code = i/64 < words.length ? words[i/64] : MATCH;
                out.write("1 rs"+i+" "+(i+1)+" A G");
                for (long c : code) out.write(" "+((c >>> (i%64)) & 1));
                out.newLine();
            }
        }
    }

    private int invoke(String name, String... extra) {
        var args = new ArrayList<>(List.of("call","--haps",temp.resolve("haps").toString(),"--sample",temp.resolve("sample").toString(),
                "--map",temp.resolve("map").toString(),"--out",temp.resolve(name).toString(),"--min-cm","0"));
        args.addAll(List.of(extra));
        try (var out = new PrintStream(OutputStream.nullOutputStream())) {
            return Germline2Cli.run(args.toArray(String[]::new),out,out);
        }
    }

    @Test void completedGappedSegmentAndDiscardedTerminalMarkers() throws Exception {
        panel(new long[][]{MATCH,DISTINCT,MATCH,DISTINCT,DISTINCT},9);
        assertEquals(0,invoke("r"));
        assertEquals(List.of("A\tB\t1\t192\t1.91\t3\t1"),Files.readAllLines(temp.resolve("r/segments.match")));
        assertTrue(Files.readString(temp.resolve("r/WARNINGS.md")).contains("9 retained terminal markers"));
    }
    @Test void diploidSwitchCanJoinDifferentHaplotypes() throws Exception {
        panel(new long[][]{MATCH,new long[]{-1,HALF,HALF,QUARTER}},0);
        assertEquals(0,invoke("dip","--gaps","0"));
        assertEquals(List.of("A\tB\t1\t128\t1.27\t2\t0"),Files.readAllLines(temp.resolve("dip/segments.match")));
        assertEquals(0,invoke("hap","--gaps","0","--haploid","true"));
        assertEquals(Set.of("A.0\tB.0\t1\t64\t0.63\t1\t0","A.1\tB.0\t65\t128\t0.63\t1\t0"),
                Set.copyOf(Files.readAllLines(temp.resolve("hap/segments.match"))));
    }
    @Test void terminalGapCounterPreservesUnsignedSourceValue() throws Exception {
        panel(new long[][]{MATCH},0);
        assertEquals(0,invoke("r"));
        assertEquals("A\tB\t1\t64\t0.63\t1\t4294967295",Files.readAllLines(temp.resolve("r/segments.match")).get(0));
        assertTrue(Files.readString(temp.resolve("r/WARNINGS.md")).contains("wrapped unsigned gap"));
    }
    @Test void dynamicSeedRequiresNextWordUntilLookaheadEnds() throws Exception {
        panel(new long[][]{MATCH,DISTINCT,MATCH},0);
        assertEquals(0,invoke("r","--dynamic","1","--gaps","0","--haploid","true"));
        assertEquals(List.of("A.0\tB.0\t129\t192\t0.63\t1\t0"),Files.readAllLines(temp.resolve("r/segments.match")));
    }
    @Test void lowComplexityWordExtendsActiveSegmentsOnly() throws Exception {
        long[] mono = {0,0,0,0};
        panel(new long[][]{mono,MATCH,mono},0);
        assertEquals(0,invoke("r","--skip","0.25","--gaps","0"));
        assertEquals(List.of("A\tB\t65\t192\t1.27\t2\t0"),Files.readAllLines(temp.resolve("r/segments.match")));
    }
    @Test void filtersMonomorphicMarkersBeforeGroupingAndClampsMapEndpoints() throws Exception {
        panel(new long[][]{{0,0,0,0},MATCH},0);
        Files.writeString(temp.resolve("map"),"position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n80 0 2\n100 0 2.75 extra\n");
        assertEquals(0,invoke("r","--maf","0.25","--gaps","0"));
        assertEquals(List.of("A\tB\t65\t128\t0.75\t1\t0"),Files.readAllLines(temp.resolve("r/segments.match")));
    }
    @Test void homologousWholeWordMatchesPreserveSelfPairs() throws Exception {
        panel(new long[][]{{0,0,-1,HALF}},0);
        assertEquals(0,invoke("r","--gaps","0"));
        assertEquals(List.of("A\tA\t1\t64\t0.63\t1\t0"),Files.readAllLines(temp.resolve("r/segments.match")));
    }
    @Test void datasetFailuresAndEmptyValidCallsAreDistinct() throws Exception {
        assertEquals(3,invoke("missing"));
        assertTrue(Files.readString(temp.resolve("missing/WARNINGS.md")).contains("Missing --haps"));
        panel(new long[][]{},4);
        assertEquals(0,invoke("short"));
        assertTrue(Files.readAllLines(temp.resolve("short/segments.match")).isEmpty());
        assertTrue(Files.readString(temp.resolve("short/WARNINGS.md")).contains("No segments passed"));
        Files.writeString(temp.resolve("haps"),"1 rs1 2 A C 0 1 . 0\n");
        assertEquals(2,invoke("bad"));
        assertFalse(Files.exists(temp.resolve("bad/segments.tsv")));
    }
    @Test void sourceDefaultFloatOutputUsesSixSignificantDigits() {
        assertEquals("0.123457",Germline2Caller.distanceText(.123456789));
        assertEquals("1.23457e-05",Germline2Caller.distanceText(.0000123456789));
        assertEquals("1e+06",Germline2Caller.distanceText(999999.9));
    }
}
