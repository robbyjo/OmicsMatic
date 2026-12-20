/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PlinkBlockRegionTest {
    @TempDir Path dir;
    private static final String HEADER = "RULE\tCHR\tSTART_BP\tEND_BP\tMATCHES\tLONGEST_BLOCKS\tMAX_BP\tN"
            + "\tGREATER\tEQUAL\tGT_FRACTION\tGE_FRACTION\tGT_LE_5PCT\tGE_LE_5PCT\tMEAN_BP\tP95_NEAREST_RANK_BP";
    private final List<String> warnings = new ArrayList<>();
    private final Map<String,Object> manifest = new LinkedHashMap<>();

    private List<String> write(PlinkBlockRegion region, int... lengths) throws IOException {
        int[] original = lengths.clone();
        region.write(lengths, dir, manifest, warnings);
        assertArrayEquals(original, lengths);
        assertEquals(lengths.length, manifest.get("region_n"));
        var report = Files.readAllLines(dir.resolve("region.tsv"));
        assertEquals(3, report.size());
        assertEquals(HEADER, report.get(0));
        for (String row : report) assertEquals(16, row.split("\t", -1).length);
        return report;
    }

    @Test void touchingEdgesIncludeWholeBlockAndPreserveAllLongestTies() throws IOException {
        var region = new PlinkBlockRegion("11:100-200");
        region.observe(1, 11, 81, 100);
        region.observe(2, 11, 101, 110);
        region.observe(3, 11, 112, 121);
        region.observe(4, 11, 200, 219);
        region.observe(5, 12, 1, 21);
        int[] lengths = Arrays.copyOf(new int[]{20, 10, 10, 20, 21}, 20);
        for (int i = 5; i < lengths.length; i++) {
            lengths[i] = 1;
            region.observe(i + 1, 12, 100 + i, 100 + i);
        }
        assertEquals(List.of(HEADER,
                "OVERLAP\t11\t100\t200\t4\t1,4\t20\t20\t1\t2\t0.05\t0.15\tTRUE\tFALSE\t4.8\t20",
                "CONTAINED\t11\t100\t200\t2\t2,3\t10\t20\t3\t2\t0.15\t0.25\tFALSE\tFALSE\t4.8\t20"),
                write(region, lengths));
        assertEquals("11:100-200", manifest.get("region"));
        assertEquals(4, manifest.get("region_overlap_matches"));
        assertEquals(2, manifest.get("region_contained_matches"));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("OVERLAP"));
    }

    @Test void pointInsideLargerBlockIsNotContainment() throws IOException {
        var region = new PlinkBlockRegion("1:10-10");
        region.observe(1, 1, 1, 22);
        assertEquals(List.of(HEADER,
                "OVERLAP\t1\t10\t10\t1\t1\t22\t1\t0\t1\t0.0\t1.0\tTRUE\tFALSE\t22.0\t22",
                "CONTAINED\t1\t10\t10\t0\tNA\tNA\t1\tNA\tNA\tNA\tNA\tNA\tNA\t22.0\t22"),
                write(region, 22));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("CONTAINED")));
    }

    @Test void exactBoundsAndOutsideBlocksAboveOneHundredKbRemainInReference() throws IOException {
        var region = new PlinkBlockRegion("11:1117952-1272172");
        region.observe(1, 11, 1, 1117951);
        region.observe(2, 11, 1117952, 1272172);
        region.observe(3, 11, 1272173, 1272173);
        region.observe(4, 12, 1117952, 1272172);
        String fields = "\t11\t1117952\t1272172\t1\t2\t154221\t4\t1\t2\t0.25\t0.75\tFALSE\tFALSE\t356598.5\t1117951";
        assertEquals(List.of(HEADER, "OVERLAP" + fields, "CONTAINED" + fields),
                write(region, 1117951, 154221, 1, 154221));
        assertTrue(warnings.isEmpty());
    }

    @Test void noMatchesStillDescribeAllOtherBlocks() throws IOException {
        var region = new PlinkBlockRegion("1:2-2");
        region.observe(1, 1, 1, 1);
        region.observe(2, 1, 3, 5);
        region.observe(3, 2, 1, 2);
        String fields = "\t1\t2\t2\t0\tNA\tNA\t3\tNA\tNA\tNA\tNA\tNA\tNA\t2.0\t3";
        assertEquals(List.of(HEADER, "OVERLAP" + fields, "CONTAINED" + fields), write(region, 1, 3, 2));
        assertEquals(2, warnings.size());
    }

    @Test void noBlocksCannotGiveAReferenceMeanOrQuantile() throws IOException {
        String fields = "\t1\t1\t2\t0\tNA\tNA\t0\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA";
        assertEquals(List.of(HEADER, "OVERLAP" + fields, "CONTAINED" + fields),
                write(new PlinkBlockRegion("1:1-2")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("No observed blocks")));
    }

    @Test void largeCoordinatesAndTotalsDoNotOverflow() throws IOException {
        var region = new PlinkBlockRegion("22:1-2147483647");
        region.observe(1, 21, 1, Integer.MAX_VALUE);
        region.observe(2, 22, 1, Integer.MAX_VALUE);
        var rows = write(region, Integer.MAX_VALUE, Integer.MAX_VALUE);
        assertEquals(2147483647.0, Double.parseDouble(rows.get(1).split("\t")[14]));
        assertTrue(rows.get(2).endsWith("\t2147483647"));
    }

    @Test void nearestRankRoundsUpAndDoesNotInterpolate() throws IOException {
        var region = new PlinkBlockRegion("1:1-3000");
        int[] lengths = new int[21];
        for (int i = 1; i <= lengths.length; i++) {
            region.observe(i, 1, 100 * i, 101 * i - 1);
            lengths[i - 1] = i;
        }
        var rows = write(region, lengths);
        assertTrue(rows.get(1).endsWith("\tTRUE\tTRUE\t11.0\t20"));
        assertTrue(rows.get(2).startsWith("CONTAINED\t1\t1\t3000\t21\t21\t21\t"));
        assertTrue(warnings.isEmpty());
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "11", "11:1", "chr11:1-2", "11:2-1", "0:1-2", "23:1-2", "X:1-2",
            "11:0-10", "11:1-0", "01:1-2", "1:01-2", "1:1-02", "1:1-2 ", "1:1-2\n", "1:1-2-3",
            "1:1e2-200", "1:2147483648-2147483649", "1:1-2147483648"})
    void rejectsNoncanonicalRegions(String input) {
        assertThrows(IOException.class, () -> new PlinkBlockRegion(input));
    }

    @Test void rejectsMismatchedLengthArraysBeforeWriting() throws IOException {
        var region = new PlinkBlockRegion("11:1-10");
        region.observe(1, 11, 1, 10);
        for (int[] invalid : List.of(new int[0], new int[]{0}, new int[]{9}, new int[]{10, 11}))
            assertThrows(IOException.class, () -> write(region, invalid));
        assertTrue(manifest.isEmpty());
        assertTrue(warnings.isEmpty());
        assertFalse(Files.exists(dir.resolve("region.tsv")));
    }

    @Test void refusesToReplaceAnExistingRegionReport() throws IOException {
        var old = Files.writeString(dir.resolve("region.tsv"), "previous");
        assertThrows(IOException.class, () -> write(new PlinkBlockRegion("11:1-2")));
        assertEquals("previous", Files.readString(old));
        assertTrue(manifest.isEmpty());
        assertTrue(warnings.isEmpty());
    }
}
