/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class T1kCallsTest {
    @TempDir Path tmp;

    private static final String EMPTY = ".\t0\t-1";
    private static final String LEGACY = "KIR3DL2\t1\tKIR3DL2*013\t14.500000\t18\t" + EMPTY;
    private static final String SINGLE = LEGACY + "\t\n";
    private static final String HEADER = "gene\tsample\talleles\n";

    private Path prediction() { return tmp.resolve("predictions.tsv"); }
    private Path calls() { return tmp.resolve("calls.tsv"); }

    private T1kCalls.Stats convert(String rows, String alleles, String sample, boolean strict) throws IOException {
        Path genotype = Files.writeString(tmp.resolve("in_genotype.tsv"), rows);
        Path representative = Files.writeString(tmp.resolve("in_allele.tsv"), alleles);
        return T1kCalls.convert(genotype, representative, sample, prediction(), calls(), strict);
    }

    private void invalid(String rows, String alleles, String sample) {
        assertThrows(IOException.class, () -> convert(rows, alleles, sample, true));
        assertFalse(Files.exists(prediction()));
        assertFalse(Files.exists(calls()));
    }

    @Test void exactPredictionShapeRawOrderAndMissingSlots() throws IOException {
        String rows = "KIR3DS1\t0\t" + EMPTY + "\t" + EMPTY + "\t\r\n" + SINGLE
                + "HLA-A\t2\tHLA-A*03:02:01N\t0.000000\t0\tHLA-A*11:12\t5.1\t60\t";
        var stats = convert(rows, "KIR3DL2*0130101 12\nHLA-A*11:12:13:01\t20\n", "S1", true);
        assertEquals(new T1kCalls.Stats(3,3,2,0,0,2), stats);
        assertEquals(HEADER + "KIR3DS1\tS1\t<MISSING> -1\t<MISSING> -1\n"
                + "KIR3DL2\tS1\t0130101 18\t<MISSING> -1\n"
                + "HLA-A\tS1\t03:02:01N 0\t11:12:13:01 60\n", Files.readString(prediction()));
        List<String> result = Files.readAllLines(calls());
        assertEquals(4, result.size());
        for (String line : result) assertEquals(17, line.split("\t", -1).length);
        assertEquals("KIR3DS1\tS1\t0\t" + EMPTY + "\t" + EMPTY + "\t\tmissing\tmissing\t0\t0\t0\t0\t9", result.get(1));
        assertEquals("KIR3DL2\tS1\t1\tKIR3DL2*013\t14.500000\t18\t" + EMPTY
                + "\t\tpositive\tmissing\t1\t0\t0\t1\t9", result.get(2));
        assertTrue(result.get(3).endsWith("\t\tzero_quality\tpositive\t1\t1\t0\t1\t9"));
    }

    @Test void tiesAndFirstSecondaryGroupOnlyWithRefinementAfterAssignment() throws IOException {
        String groups = "A*04:30,A*11:06,A*01:09;3.000001;0|A*28:15;3;17";
        String rows = "A\t2\tA*03:10,A*04:21\t1.5\t5\tA*01:02,A*04:22\t1\t6\t" + groups + "\n";
        // 04:30 matches both 04 candidates equally. 11:06 matches neither. 01:09 favors slot two.
        var stats = convert(rows, "A*01:09:01 5\nA*04:30:03 6\n", "demo", true);
        assertEquals(new T1kCalls.Stats(1,2,2,2,2,2), stats);
        assertEquals(HEADER + "A\tdemo\t03:10|04:21|04:30:03|11:06 5\t01:02|04:22|01:09:01 6\n",
                Files.readString(prediction()));
        assertTrue(Files.readAllLines(calls()).get(1).endsWith("\t" + groups + "\tpositive\tpositive\t2\t2\t2\t2\t9"));
    }

    @Test void representativeUsesFirstPrefixAndCurrentCandidateOrder() throws IOException {
        String rows = "B\t2\tB*01,B*01:02\t4\t9\tB*01:02:05\t3\t7\t\n";
        var stats = convert(rows, "B*01:02:05:03 60\nB*01:02:09:04 3\n", "s", true);
        assertEquals(2, stats.refinements());
        assertEquals(HEADER + "B\ts\t01:02:05:03|01:02:09:04 9\t01:02:05 7\n", Files.readString(prediction()));
    }

    @Test void sameSeriesCanRecurAfterZeroQualityAndExactHitConsumesRepresentative() throws IOException {
        String rows = "B\t2\tB*01:12\t0.3\t0\tB*01\t7\t12\t\n";
        var stats = convert(rows, "B*01:12 12\nB*09:01 40\n", "s", true);
        assertEquals(new T1kCalls.Stats(1,2,1,0,0,0), stats);
        assertEquals(HEADER + "B\ts\t01:12 0\t01 12\n", Files.readString(prediction()));
    }

    @Test void samePrimaryNameAllowedAcrossSlotsWhenFirstQualityIsZero() throws IOException {
        String rows = "B\t2\tB*01\t0.3\t0\tB*01\t7\t12\t\n";
        var stats = convert(rows, "B*01:12 12\nB*01:03 35\n", "s", true);
        assertEquals(new T1kCalls.Stats(1,2,1,0,0,2), stats);
        assertEquals(HEADER + "B\ts\t01:12 0\t01:03 12\n", Files.readString(prediction()));
    }

    @Test void secondaryCannotMakeASecondPrimaryCall() throws IOException {
        var stats = convert(LEGACY + "\tKIR3DL2*602;8.1;41\n", "", "s", true);
        assertEquals(new T1kCalls.Stats(1,1,1,0,1,0), stats);
        assertEquals(HEADER + "KIR3DL2\ts\t013|602 18\t<MISSING> -1\n", Files.readString(prediction()));
    }

    @Test void allMissingWithAnEmptyRepresentativeFile() throws IOException {
        var stats = convert("KIR2DP1\t0\t" + EMPTY + "\t" + EMPTY + "\t\n", "", "s", true);
        assertEquals(new T1kCalls.Stats(1,0,0,0,0,0), stats);
        assertEquals(HEADER + "KIR2DP1\ts\t<MISSING> -1\t<MISSING> -1\n", Files.readString(prediction()));
    }

    @Test void explicitlyPermittedEightFieldExample() throws IOException {
        var stats = convert(LEGACY + "\n", "", "s", false);
        assertEquals(new T1kCalls.Stats(1,1,1,0,0,0), stats);
        assertEquals(HEADER + "KIR3DL2\ts\t013 18\t<MISSING> -1\n", Files.readString(prediction()));
        assertTrue(Files.readAllLines(calls()).get(1).endsWith("\t8"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "\n", LEGACY, SINGLE + SINGLE, SINGLE + "\n", SINGLE + LEGACY,
            LEGACY + "\t\t", "gene\tnum_diff_alleles\tallele_1\tabundance_1\tquality_1\tallele_2\tabundance_2\tquality_2\tsecondary_alleles",
            "A\t0\tA*01\t5\t12\t.\t0\t-1\t", "A\t1\t.\t0\t-1\t.\t0\t-1\t",
            "A\t2\t.\t0\t-1\tA*02\t5\t9\t", "A\t0\t.\t1\t-1\t.\t0\t-1\t",
            "A\t0\t.\t0\t0\t.\t0\t-1\t", "A\t0\t.\t0\t-1\t.\t0\t-1\tA*01;1;0"})
    void rejectsMalformedTablesAndCounts(String rows) { invalid(rows, "", "s"); }

    @ParameterizedTest
    @ValueSource(strings = {"B*01\t1\t1", "A\t1\t1", "A*\t1\t1", "A*01::02\t1\t1",
            "A*01,\t1\t1", "A*01,B*02\t1\t1", "A*01\tNaN\t9", "A*01\tInfinity\t9",
            "A*01\t-2.0\t9", "A*01\t\t9", "A*01\t1\t-1", "A*01\t1\t61", "A*01\t1\t4.5"})
    void rejectsMalformedPrimary(String triple) { invalid("A\t1\t" + triple + "\t" + EMPTY + "\t", "", "s"); }

    @ParameterizedTest
    @ValueSource(strings = {"KIR3DL2*004;2", "KIR3DL2*004;2;1|", "KIR3DL2*004;2;1|KIR3DL2*011;-1;1",
            "KIR3DL2*004;2;1|KIR3DL2*018;3;65", "KIR3DS1*004;1;1", ".;0;-1", ";1;1"})
    void validatesEvenUnusedSecondaryGroups(String extra) { invalid(LEGACY + "\t" + extra, "", "s"); }

    @ParameterizedTest
    @ValueSource(strings = {"KIR3DL2*01300", "KIR3DS1*011 3", "KIR3DL2* 4", "KIR3DL2*01300 4 garbage",
            "KIR3DL2*013 4\n\n", "KIR3DL2*013 -1", "KIR3DL2*013 1\nKIR3DL2*013: 2"})
    void rejectsMalformedOrUnrelatedRepresentative(String allele) { invalid(SINGLE, allele, "s"); }

    @ParameterizedTest
    @ValueSource(strings = {"", " ", "sample\tother", "a\nb", "name\r"})
    void preventsBrokenSampleFields(String sample) { invalid(SINGLE, "", sample); }

    @Test void existingCallsArePreservedAndNewPredictionRolledBack() throws IOException {
        Files.writeString(calls(), "original");
        assertThrows(FileAlreadyExistsException.class, () -> convert(SINGLE, "", "s", true));
        assertEquals("original", Files.readString(calls()));
        assertFalse(Files.exists(prediction()));
    }

    @Test void existingPredictionIsPreserved() throws IOException {
        Files.writeString(prediction(), "original");
        assertThrows(FileAlreadyExistsException.class, () -> convert(SINGLE, "", "s", true));
        assertEquals("original", Files.readString(prediction()));
        assertFalse(Files.exists(calls()));
    }
}
