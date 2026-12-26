/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class LipidProfilesTest {
    private static final String HEADER = "SNP\tApoB\tIDL-P\tS-LDL-P\n";
    private static final String PAIR = HEADER + "a\t1\t-1\t0\nb\t1\t0\t-1\n";
    private static final String MAP = "SNP\tregion\n";
    private static final String ORDER = "SNP\tregion\tpriority\n";
    @TempDir Path dir;
    private int calls;

    private Path map(String text) throws IOException {
        return Files.writeString(dir.resolve("regions.tsv"), text);
    }

    private Path run(int expected, String data, Path regions) throws IOException {
        Path input = dir.resolve("betas.tsv");
        if (data != null) Files.writeString(input, data);
        Path out = dir.resolve("profiles " + ++calls);
        var args = new ArrayList<>(List.of("profiles", "--input", input.toString(), "--out", out.toString()));
        if (regions != null) args.addAll(List.of("--regions", regions.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, UTF_8)) {
            assertEquals(expected, LipidHeatmapCli.run(args.toArray(String[]::new), log, log), bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        assertFalse(Files.exists(out.resolve("work")));
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(marker), bytes::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        } else {
            assertEquals("SNP1\tSNP2\ttraits\tpearson\tsimilar\tregion1\tregion2\tstatus",
                    Files.readAllLines(out.resolve("profiles.tsv")).get(0));
        }
        return out;
    }

    private static void noSelection(Path out) {
        assertFalse(Files.exists(out.resolve("decisions.tsv")));
        assertFalse(Files.exists(out.resolve("selected.tsv")));
    }

    @Test void orientsByApoBRetainsAllMaximaAndUsesSignedPearsonInInputOrder() throws IOException {
        Path out = run(0, "SNP\tIDL-P\tApoB\tS-LDL-P\nz\t2\t-2\t-1\na\t-6\t6\t3\nm\t6\t2\t3\n", null);
        assertEquals(List.of("SNP\tIDL-P\tApoB\tS-LDL-P", "z\t-1.0\t1.0\t0.5", "a\t-1.0\t1.0\t0.5",
                "m\t1.0\t0.3333333333333333\t0.5"), Files.readAllLines(out.resolve("scaled.tsv")));
        assertEquals(List.of("SNP\ttrait\tabsolute_max\tflipped", "z\tIDL-P\t2.0\ttrue", "z\tApoB\t2.0\ttrue",
                "a\tIDL-P\t6.0\tfalse", "a\tApoB\t6.0\tfalse", "m\tIDL-P\t6.0\tfalse"),
                Files.readAllLines(out.resolve("maxima.tsv")));
        var rows = Files.readAllLines(out.resolve("profiles.tsv"));
        assertEquals(4, rows.size());
        for (int i = 1; i <= 3; i++) {
            String[] row = rows.get(i).split("\t");
            assertEquals(List.of("z:a", "z:m", "a:m").get(i - 1), row[0] + ":" + row[1]);
            assertEquals("3", row[2]);
            assertEquals(i == 1 ? 1 : -1, Double.parseDouble(row[3]), 1e-14);
            assertArrayEquals(new String[]{Boolean.toString(i == 1), "NA", "NA", "NO_REGION_MAP"},
                    Arrays.copyOfRange(row, 4, 8));
        }
        noSelection(out);
    }

    @Test void halfIsNotSimilarAndRegionMapAloneDoesNotSelect() throws IOException {
        // Both centered rows have squared length two and their dot product is one.
        Path out = run(0, PAIR + "c\t2\t-2\t0\nd\t3\t-3\t0\n",
                map(MAP + "d\tY\nc\tX\nb\tX\na\tX\n"));
        var rows = Files.readAllLines(out.resolve("profiles.tsv"));
        assertEquals(7, rows.size());
        assertEquals(0.5, Double.parseDouble(rows.get(1).split("\t")[3]), 1e-15);
        assertTrue(rows.get(1).endsWith("\tfalse\tX\tX\tNOT_SIMILAR"), rows.get(1));
        assertTrue(rows.get(2).endsWith("\ttrue\tX\tX\tSIMILAR"), rows.get(2));
        assertTrue(rows.get(3).endsWith("\ttrue\tX\tY\tDIFFERENT_REGION"), rows.get(3));
        noSelection(out);
    }

    @Test void constantsAreUndefinedAndCannotEnterPrioritySelection() throws IOException {
        String data = PAIR + "flat\t-3\t-3\t-3\n";
        Path out = run(0, data, null);
        var rows = Files.readAllLines(out.resolve("profiles.tsv"));
        assertEquals("a\tflat\t3\tNA\tNA\tNA\tNA\tCONSTANT", rows.get(2));
        assertEquals("b\tflat\t3\tNA\tNA\tNA\tNA\tCONSTANT", rows.get(3));
        noSelection(out);
        run(2, data, map(ORDER + "flat\tX\t1\na\tX\t2\nb\tX\t3\n"));
    }

    @Test void onlyRetainedProfilesCanExcludeLaterRowsAndPriorityBeatsLargestCorrelation() throws IOException {
        // Oriented A and C are orthogonal. B is proportional to A+C and D to 3A+4C.
        // B cannot exclude C after A excludes B. D matches C more closely, but A has priority.
        String header = "SNP\tApoB\tIDL-P\tS-LDL-P\tXS-VLDL-P\n";
        String c = "C\t-2.0\t2.0\t-2.0\t2.0\n";
        String a = "A\t3.0\t3.0\t-3.0\t-3.0\n";
        String e = "E\t1.0\t1.0\t-1.0\t-1.0\n";
        Path out = run(0, header + "B\t2\t0\t0\t-2\n" + c + "D\t7\t-1\t1\t-7\n" + a + e,
                map(ORDER + "D\tX\t4\nA\tX\t1\nE\tY\t1\nC\tX\t3\nB\tX\t2\n"));
        var rows = Files.readAllLines(out.resolve("decisions.tsv"));
        assertEquals(6, rows.size());
        assertEquals("SNP\tregion\tpriority\tdecision\trepresentative\tpearson", rows.get(0));
        assertTrue(rows.get(1).startsWith("B\tX\t2\tDROP\tA\t"), rows.get(1));
        assertEquals(Math.sqrt(0.5), Double.parseDouble(rows.get(1).split("\t")[5]), 1e-14);
        assertEquals("C\tX\t3\tKEEP\tC\tNA", rows.get(2));
        assertTrue(rows.get(3).startsWith("D\tX\t4\tDROP\tA\t"), rows.get(3));
        assertEquals(0.6, Double.parseDouble(rows.get(3).split("\t")[5]), 1e-14);
        assertEquals("A\tX\t1\tKEEP\tA\tNA", rows.get(4));
        assertEquals("E\tY\t1\tKEEP\tE\tNA", rows.get(5));
        assertEquals(header + c + a + e, Files.readString(out.resolve("selected.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"region\tSNP\nX\ta\nX\tb\n", "SNP\tregion\trank\na\tX\t1\nb\tX\t2\n",
            MAP + "a\tX\n", MAP + "a\tX\nb\tX\nc\tZ\n", MAP + "a\tX\nb\tX\na\tY\n",
            MAP + "a\tX\nB\tX\n", MAP + "a\tX\nb\t\n", ORDER + "a\tX\t1\nb\tX\t1\n",
            ORDER + "a\tX\t1\nb\tX\t0\n", ORDER + "a\tX\t1\nb\tX\t2.5\n", ORDER + "a\tX\t1\nb\tX\n"})
    void rejectsMalformedOrMisalignedRegionMaps(String regions) throws IOException {
        run(2, PAIR, map(regions));
    }

    @ParameterizedTest
    @ValueSource(strings = {"SNP\tApoB\tIDL-P\na\t1\t-1\nb\t1\t0\n", "SNP\tT1\tT2\tT3\na\t1\t-1\t0\nb\t1\t0\t-1\n",
            HEADER + "a\t1\t2\t3\n", PAIR + "a\t1\t2\t3\n", PAIR + "c\t0\t2\t3\n",
            PAIR + "c\t1\tNA\t3\n", PAIR + "c\t1\t2\tInfinity\n"})
    void rejectsIncompleteOrUnorientableProfiles(String data) throws IOException {
        run(2, data, null);
    }

    @Test void unavailableInputOrRequestedMapSkipsWithoutPartialTables() throws IOException {
        run(3, null, null);
        run(3, PAIR, dir.resolve("missing.tsv"));
    }

    @Test void additiveOffsetsPreserveStrictEqualityAndSelection() throws IOException {
        Path out = run(0, HEADER + "a\t1000000\t1000001\t1000002\nb\t1000000\t1000002\t1000001\n",
                map(ORDER + "a\tX\t1\nb\tX\t2\n"));
        assertTrue(Files.readAllLines(out.resolve("profiles.tsv")).get(1).endsWith("\t0.5\tfalse\tX\tX\tNOT_SIMILAR"));
        assertEquals(3, Files.readAllLines(out.resolve("selected.tsv")).size());
    }

    @Test void strictBoundaryUsesDecimalTokensBeforeRounding() throws IOException {
        Path out = run(0, PAIR + "c\t1.00000000000000000001\t0\t-1\nd\t0.99999999999999999999\t0\t-1\n", null);
        var pairs = Files.readAllLines(out.resolve("profiles.tsv"));
        assertEquals("false", pairs.get(1).split("\t")[4]);
        assertEquals("true", pairs.get(2).split("\t")[4]);
        assertEquals("false", pairs.get(3).split("\t")[4]);
    }

    @Test void validateRawAndScaledEffectsBeforeClusterOrProfileUse() throws IOException {
        run(2, PAIR + "c\t1\t1e-600\t2\n", null);
        run(2, PAIR + "c\t1\t1e-300\t1e300\n", null);
        run(2, PAIR + "NA\t2\t1\t0\n", null);
    }
}
