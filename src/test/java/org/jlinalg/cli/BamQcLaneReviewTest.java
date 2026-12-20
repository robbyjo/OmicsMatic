/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class BamQcLaneReviewTest {
    private static final String[] NAMES = ("""
            SAMPLE_ID LANE FAILURE_FLAGS JOINT_CALLING_FLAGS STRICT_FLAGS TOTAL_BPS TOTAL_READ_PAIRS READ_LENGTH
            MEAN_BASE_QUAL_PER_READ STD_BASE_QUAL_PER_READ MEAN_N_COUNT_PER_READ STD_N_COUNT_PER_READ
            MEAN_GC_CONTENT_PER_READ STD_GC_CONTENT_PER_READ MEAN_BASE_QUAL_PER_POSITION STD_BASE_QUAL_PER_POSITION
            MEAN_N_PER_POSITION STD_N_PER_POSITION MEAN_A_PER_POSITION STD_A_PER_POSITION
            MEAN_C_PER_POSITION STD_C_PER_POSITION MEAN_G_PER_POSITION STD_G_PER_POSITION
            MEAN_T_PER_POSITION STD_T_PER_POSITION 32_MER_ERROR_RATE ADAPTER_8_MERS MARKED_DUPLICATE
            UNMAPPED BOTH_UNMAPPED FIRST_UNMAPPED SECOND_UNMAPPED PROPER_PAIRS PROPER_PAIRS_AUTOSOME
            FF_RR_PAIRS MEAN_COVERAGE STD_COVERAGE MEAN_INSERT_SIZE STD_INSERT_SIZE ADAPTER_INSERT_SIZE
            MAPPING_QUAL_60 MAPPING_QUAL_40 MAPPING_QUAL_20 MEAN_MISMATCHES MEAN_DELETIONS MEAN_INSERTIONS
            NZ_DELETIONS NZ_INSERTIONS CLIPPED_5_PRIME CLIPPED_3_PRIME C>A G>A T>A A>C G>C T>C
            """).strip().split("\\s+");
    private static final String HEADER = String.join("\t", NAMES) + "\n";
    // Table S24's 52 numeric columns, with zero placeholders wherever no rule is specified.
    private static final String[] LOWER = ("3e8 0 0 30 -1 -1 -1 39 -1 30 -1 -1 -1 25 -1 15.5 -1 17 -1 25 -1 0 "
            + "-1 -1 -1 -1 -1 -1 0 95 -1 0.1 -1 -1 0 -1 0 0 0 -1 0 0 -1 -1 -1 -1 0.3 0.4 0.3 0.3 0.3 0.3").split(" ");
    private static final String[] UPPER = ("1e14 0 0 100 10 10 30 45 15 100 6 10 10 35 10 25 10 24 10 33 10 0 "
            + "5 60 20 30 30 30 0 1000 0.1 100000 100000 10000 0 20 0 0 0 5 0 0 0.1 0.1 6 30 0.7 0.6 0.7 0.7 0.7 0.7").split(" ");
    private static final String CODES = "C--QQNNGGQQNNBBBBBBBB-ADUUUU-PoCCI-A---m--dIccOOOOOO";

    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private static String[] row(String id, String[] values) {
        String[] row = new String[NAMES.length];
        row[0] = "Sample";
        row[1] = id;
        row[2] = "";
        row[3] = "-";
        row[4] = "QKmi";
        System.arraycopy(values, 0, row, 5, values.length);
        return row;
    }

    private static void set(String[] row, String name, String value) {
        row[Arrays.asList(NAMES).indexOf(name)] = value;
    }

    private static String line(String[] row) { return String.join("\t", row) + "\n"; }

    private List<BamQcLaneReview.Decision> run(String text) throws IOException {
        return BamQcLaneReview.review(Files.writeString(dir.resolve("input.tsv"), text),
                dir.resolve("decisions.tsv"), dir.resolve("details.tsv"), warnings);
    }

    @ParameterizedTest @ValueSource(booleans = {true, false})
    void everyBoundInclusiveWithExactDecimalsBeyondEachEdge(boolean lower) throws IOException {
        String[] limits = lower ? LOWER : UPPER;
        StringBuilder input = new StringBuilder(HEADER).append(line(row("edge", limits)));
        var expected = new ArrayList<BamQcLaneReview.Decision>();
        expected.add(new BamQcLaneReview.Decision("Sample", "edge", "PASS", "-"));
        BigDecimal delta = new BigDecimal(lower ? "-1e-25" : "1e-25");
        for (int i = 0; i < CODES.length(); i++) {
            String code = CODES.substring(i, i + 1);
            if (code.equals("-")) continue;
            String[] sample = row("beyond_" + i, limits);
            sample[5 + i] = new BigDecimal(limits[i]).add(delta).toPlainString();
            input.append(line(sample));
            expected.add(new BamQcLaneReview.Decision("Sample", sample[1], "EXCLUDE", code));
        }
        assertEquals(43, expected.size());
        assertEquals(expected, run(input.toString()));
        var details = Files.readAllLines(dir.resolve("details.tsv"));
        assertEquals("sample_id\tlane\tmetric\tobserved\tmin\tmax\tcode\tresult", details.get(0));
        assertEquals(1 + 43 * 42, details.size());
        int tested = 0;
        for (int i = 0; i < CODES.length(); i++) {
            if (CODES.charAt(i) == '-') continue;
            assertEquals(String.join("\t", "Sample", "edge", NAMES[5 + i], limits[i], LOWER[i], UPPER[i],
                    CODES.substring(i, i + 1), "PASS"), details.get(++tested));
            assertTrue(details.get(tested * 42 + tested).endsWith("\tFLAG"));
        }
        assertTrue(warnings.stream().anyMatch(s -> s.contains("EXCLUDE")));
    }

    @Test void reverseInputOrderAndPaddingKeepDistinctCodesInTableOrder() throws IOException {
        String[] names = NAMES.clone(), values = row("B", LOWER);
        Arrays.fill(values, 5, values.length, "1e15");
        Collections.reverse(Arrays.asList(names));
        Collections.reverse(Arrays.asList(values));
        var decisions = run(" " + String.join(" \t ", names) + " \r\n " + String.join(" \t ", values) + " ");
        assertEquals(List.of(new BamQcLaneReview.Decision("Sample", "B", "EXCLUDE", "CQNGBADUPoImdcO")), decisions);
        assertEquals("Sample\tB\tTOTAL_BPS\t1e15\t3e8\t1e14\tC\tFLAG",
                Files.readAllLines(dir.resolve("details.tsv")).get(1));
    }

    @Test void upstreamFlagsAndUnboundedMeasurementsDoNotSetTableCodes() throws IOException {
        String[] values = row("one", LOWER);
        set(values, "READ_LENGTH", "variable");
        set(values, "32_MER_ERROR_RATE", "NA");
        set(values, "FAILURE_FLAGS", " Qi ");
        set(values, "JOINT_CALLING_FLAGS", " ");
        set(values, "STRICT_FLAGS", "-");
        assertEquals(List.of(new BamQcLaneReview.Decision("Sample", "one", "PASS", "-")), run(HEADER + line(values)));
        assertTrue(warnings.isEmpty());
        assertEquals("sample_id\tlane\tstatus\tflags\tunavailable_count\tfailure_flags\tjoint_calling_flags\tstrict_flags\n"
                + "Sample\tone\tPASS\t-\t0\tQi\t\t-\n", Files.readString(dir.resolve("decisions.tsv")));
    }

    @ParameterizedTest @ValueSource(strings = {"", "NA", "NaN", "-nan", "+NaN", ".", "n/a", "NULL"})
    void incompleteEvidenceRetainsTokenAndExclusionTakesPriority(String token) throws IOException {
        String[] a = row("lane", UPPER);
        set(a, "T>C", token);
        String[] b = a.clone();
        b[0] = "sample";
        set(b, "NZ_INSERTIONS", "0.10000000000000000001");
        var decisions = run(HEADER + line(a) + line(b));
        assertEquals(List.of(new BamQcLaneReview.Decision("Sample", "lane", "REVIEW", "-"),
                new BamQcLaneReview.Decision("sample", "lane", "EXCLUDE", "I")), decisions);
        assertEquals("Sample\tlane\tT>C\t" + token + "\t0.3\t0.7\tO\tUNAVAILABLE",
                Files.readAllLines(dir.resolve("details.tsv")).get(42));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("UNAVAILABLE")));
        assertTrue(Files.readString(dir.resolve("decisions.tsv")).contains("EXCLUDE\tI\t1\t\t-\tQKmi"));
    }

    @Test void noLanes() throws IOException {
        assertTrue(run(HEADER).isEmpty());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("NO_RESULT")));
    }

    @ParameterizedTest @ValueSource(strings = {"missing", "extra", "lowercase", "repeated", "blank"})
    void rejectsBadHeaders(String condition) {
        String bad = switch (condition) {
            case "missing" -> HEADER.substring(HEADER.indexOf('\t') + 1);
            case "extra" -> "other\t" + HEADER;
            case "lowercase" -> HEADER.replace("LANE", "lane");
            case "repeated" -> HEADER.replace("LANE", " SAMPLE_ID ");
            default -> HEADER.replace("LANE", "");
        };
        assertThrows(IOException.class, () -> run(bad + line(row("one", LOWER))));
    }

    @ParameterizedTest @ValueSource(strings = {"duplicate", "sample", "lane", "short", "extra", "bad", "nonfinite", "unbounded"})
    void rejectsLateErrorsWithoutPartialReports(String problem) {
        String[] bad = row("two", UPPER);
        switch (problem) {
            case "duplicate" -> bad[1] = " one ";
            case "sample" -> bad[0] = "";
            case "lane" -> bad[1] = " ";
            case "short" -> bad = Arrays.copyOf(bad, 56);
            case "extra" -> bad[56] += "\t";
            case "bad" -> set(bad, "TOTAL_BPS", "1e");
            case "nonfinite" -> set(bad, "FF_RR_PAIRS", "Infinity");
            case "unbounded" -> set(bad, "READ_LENGTH", "other");
        }
        String input = HEADER + line(row("one", LOWER)) + line(bad);
        assertThrows(IOException.class, () -> run(input));
        assertFalse(Files.exists(dir.resolve("decisions.tsv")));
        assertFalse(Files.exists(dir.resolve("details.tsv")));
    }

    @ParameterizedTest @ValueSource(strings = {"decisions.tsv", "details.tsv"})
    void neverReplacesPriorReports(String name) throws IOException {
        Path existing = Files.writeString(dir.resolve(name), "previous");
        assertThrows(IOException.class, () -> run(HEADER + line(row("one", LOWER))));
        assertEquals("previous", Files.readString(existing));
        assertFalse(Files.exists(dir.resolve(name.equals("decisions.tsv") ? "details.tsv" : "decisions.tsv")));
    }
}
