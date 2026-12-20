/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class ImmuannotCompareTest {
    private static final String TRUTH = "gene\tsample\talleles1\talleles2\n";
    private static final String PRED = "gene\tsample\talleles\n";
    private static final String SCORES = "gene\tsample\tbase\tpred\tqual\taccuracy\tbase_length\tavail\n";
    private static final String BASE = "HLA-A\tS\t01:01\t02:01\n";
    private static final String CALL = "HLA-A\tS\t01:01 12\t02:01 20\n";
    @TempDir Path dir;

    private Path output() { return dir.resolve("scores.tsv"); }

    private ImmuannotCompare.Stats compare(String truth, String calls) throws IOException {
        return ImmuannotCompare.compare(Files.writeString(dir.resolve("base.tsv"), TRUTH + truth),
                Files.writeString(dir.resolve("pred.tsv"), PRED + calls), output());
    }

    private String data() throws IOException {
        String result = Files.readString(output());
        assertTrue(result.startsWith(SCORES));
        return result.substring(SCORES.length());
    }

    private T1kEvaluation.Stats evaluate() throws IOException {
        return T1kEvaluation.summarize(output(), dir.resolve("summary.tsv"));
    }

    @Test void unionSortedByGeneThenSampleKeepsOneSidedInputsAndDuplicateCopies() throws IOException {
        var stats = compare("KIR2DL1\tA\t001\t<HAPLOID>\nHLA-A\tT\t02:01\t02:01\n",
                "HLA-A\tT\t02:01 10\t02:01 10\nHLA-A\tA\t03:01 0\t<MISSING> -1\n");
        assertEquals(new ImmuannotCompare.Stats(6, 3, 1, 4), stats);
        assertEquals("HLA-A\tA\t<INPUT_MISSING>\t03:01\t0\t0\tnan\tNA\n"
                + "HLA-A\tA\t<INPUT_MISSING>\t<MISSING>\t-1\t0\tnan\tNA\n"
                + "HLA-A\tT\t02:01\t02:01\t10\t2\t2\tNA\n".repeat(2)
                + "KIR2DL1\tA\t001\t<INPUT_MISSING>\t0\t0\tnan\tNA\n"
                + "KIR2DL1\tA\t<HAPLOID>\t<INPUT_MISSING>\t0\t0\tnan\tNA\n", data());
        assertEquals(new T1kEvaluation.Stats(6,2,1,1,2,0,2,0,true), evaluate());
    }

    @Test void totalPrefixScoreCanOverrideTheBestIndividualAssignment() throws IOException {
        compare("HLA-A\tS\t01:01|02:01\t01:02\n", CALL);
        assertEquals("HLA-A\tS\t01:02\t01:01\t12\t1\t2\tNA\n"
                + "HLA-A\tS\t01:01|02:01\t02:01\t20\t2\t2\tNA\n", data());
    }

    @Test void equalCopyCountsPermuteTruthAndPreservePredictedQualityOrder() throws IOException {
        compare(BASE, "HLA-A\tS\t02:01 2\t01:01 3\n");
        assertEquals("HLA-A\tS\t02:01\t02:01\t2\t2\t2\tNA\n"
                + "HLA-A\tS\t01:01\t01:01\t3\t2\t2\tNA\n", data());
    }

    @Test void scoreTiesRetainInputOrderEvenWhenLengthsDifferAcrossCopies() throws IOException {
        compare("HLA-A\tS\t01:03:01:04\t01:04\n", "HLA-A\tS\t01:02 5\t01:01 6\n");
        assertEquals("HLA-A\tS\t01:03:01:04\t01:02\t5\t1\t4\tNA\n"
                + "HLA-A\tS\t01:04\t01:01\t6\t1\t2\tNA\n", data());
    }

    @Test void extraPredictionsArePermutedWithTheirQualityAndUnpairedCopiesAreRetained() throws IOException {
        var stats = compare(BASE, "HLA-A\tS\t04:01;02:01 0\t01:01 20\n");
        assertEquals(new ImmuannotCompare.Stats(3,1,1,1), stats);
        assertEquals("HLA-A\tS\t01:01\t01:01\t20\t2\t2\tNA\n"
                + "HLA-A\tS\t02:01\t02:01\t0\t2\t2\tNA\n"
                + "HLA-A\tS\t<MISSING>\t04:01\t0\t0\tnan\tNA\n", data());
        assertEquals(3, evaluate().retained());
    }

    @Test void extraBaselineCopiesRemainInOriginalOrderFollowingOptimalPrefix() throws IOException {
        var stats = compare("HLA-A\tS\t03:01;02:01\t04:02;01:01;05:01\n", CALL);
        assertEquals(new ImmuannotCompare.Stats(5,1,1,3), stats);
        assertEquals("HLA-A\tS\t01:01\t01:01\t12\t2\t2\tNA\n"
                + "HLA-A\tS\t02:01\t02:01\t20\t2\t2\tNA\n"
                + "HLA-A\tS\t03:01\t<MISSING>\t0\t0\tnan\tNA\n"
                + "HLA-A\tS\t04:02\t<MISSING>\t0\t0\tnan\tNA\n"
                + "HLA-A\tS\t05:01\t<MISSING>\t0\t0\tnan\tNA\n", data());
    }

    @Test void shortKirFieldsHaveNullPaddingAndUseThreeFieldDenominators() throws IOException {
        compare("KIR2DL1\tS\t001\t0020101N\n", "KIR2DL1\tS\t001 10\t00201 51\n");
        assertEquals("KIR2DL1\tS\t001\t001\t10\t3\t3\tNA\n"
                + "KIR2DL1\tS\t0020101N\t00201\t51\t2\t3\tNA\n", data());
        assertEquals(1, evaluate().kirMatches());
    }

    @Test void markersScoreAsFourNullsIncludingHaploidAndUnknown() throws IOException {
        compare("HLA-A\tA\t<UNKNOWN>\t<HAPLOID>\n", "HLA-A\tA\t<MISSING> -1\t03:01 9\n");
        assertEquals("HLA-A\tA\t<UNKNOWN>\t<MISSING>\t-1\t4\t4\tNA\n"
                + "HLA-A\tA\t<HAPLOID>\t03:01\t9\t0\t4\tNA\n", data());
        assertEquals(1, evaluate().mhcMatches());
    }

    @Test void newSuffixAndNullExpressionDoNotReplaceRawAlleleText() throws IOException {
        compare("HLA-A\tA\t01:01:01:new\t02:04:01N\n",
                "HLA-A\tA\t1:1:1:03Q 0\t02:04:1L 60\n");
        assertEquals("HLA-A\tA\t01:01:01:new\t1:1:1:03Q\t0\t3\t3\tNA\n"
                + "HLA-A\tA\t02:04:01N\t02:04:1L\t60\t3\t3\tNA\n", data());
        assertEquals(2, evaluate().mhcMatches());
    }

    @Test void terminalAsteriskAndLastFieldSlashOptionsPreserveSourceSpelling() throws IOException {
        compare("HLA-A\tS\t01:02/03\t02:01*\n", "HLA-A\tS\t01:03* 2\t02:01/04 8\n");
        assertEquals("HLA-A\tS\t01:02/03\t01:03*\t2\t2\t2\tNA\n"
                + "HLA-A\tS\t02:01*\t02:01/04\t8\t2\t2\tNA\n", data());
        assertEquals(2, evaluate().mhcMatches());
    }

    @Test void tiedOptionsWithDifferentBestLengthsAreRejectedOnlyWhenUsed() throws IOException {
        compare("HLA-A\tS\t01:01|02:03:04\t03:01\n", "HLA-A\tS\t01:01 0\t03:01 3\n");
        assertEquals(2, evaluate().mhcMatches());
    }

    @Test void cannotAssignAnArbitraryBaselineLengthEvenAfterAValidPair() {
        IOException error = assertThrows(IOException.class, () -> compare(
                BASE+"HLA-B\tS\t04:01|04:01:02\t03:01\n", CALL+"HLA-B\tS\t04:01 2\t03:01 20\n"));
        assertTrue(error.getMessage().contains("baseline lengths"));
        assertFalse(Files.exists(output()));
    }

    @Test void largeTieUsesTheFirstPermutationWithoutFactorialStorage() throws IOException {
        String first = String.join(";", java.util.Collections.nCopies(15,"01:01"));
        String joined = "HLA-A\tS\t" + first + "\t02:01\n";
        var stats = compare(joined, "HLA-A\tS\t"+first+" 12\t02:01 21\n");
        assertEquals(new ImmuannotCompare.Stats(16,1,1,0), stats);
        assertEquals("HLA-A\tS\t01:01\t01:01\t12\t2\t2\tNA\n".repeat(15)
                + "HLA-A\tS\t02:01\t02:01\t21\t2\t2\tNA\n", data());
    }

    @Test void excessiveCopiesHaveAnExplicitLimit() {
        String list = String.join(";", java.util.Collections.nCopies(16,"01:01"));
        IOException error = assertThrows(IOException.class, () -> compare("HLA-A\tS\t"+list+"\t02:01\n", CALL));
        assertTrue(error.getMessage().contains("16 copies"));
        assertFalse(Files.exists(output()));
    }

    @Test void emptyInputsProduceHeaderOnly() throws IOException {
        assertEquals(new ImmuannotCompare.Stats(0,0,0,0),compare("",""));
        assertEquals("", data());
    }

    @Test void compressedInputCommentsAndCrLfDoNotChangeTheScore() throws IOException {
        Path gz = dir.resolve("truth.tsv.gz");
        try (var writer = new GZIPOutputStream(Files.newOutputStream(gz))) {
            writer.write((TRUTH+BASE).replace("\n","\r\n").getBytes(StandardCharsets.UTF_8));
        }
        ImmuannotCompare.compare(gz, Files.writeString(dir.resolve("calls.tsv"),"# command\n"+PRED+CALL),output());
        assertEquals(List.of("HLA-A\tS\t01:01\t01:01\t12\t2\t2\tNA",
                "HLA-A\tS\t02:01\t02:01\t20\t2\t2\tNA"), data().lines().toList());
    }

    @Test void preexistingOutputIsPreserved() throws IOException {
        Files.writeString(output(),"keep");
        assertThrows(FileAlreadyExistsException.class, () -> compare(BASE,CALL));
        assertEquals("keep", Files.readString(output()));
    }

    @Test void requiredHeadersCannotBeInterchanged() throws IOException {
        Path base = Files.writeString(dir.resolve("header"),PRED+CALL);
        assertThrows(IOException.class, () -> ImmuannotCompare.compare(base,base,output()));
        assertFalse(Files.exists(output()));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "1", "02:", "G", "01,02", "01|", "01//02", "01:02/03|01:04",
            "02:03/04:05", "01:02:03:04:05", "01N", "00101N", "<INPUT_MISSING>", "<OTHER>", "01;;02"})
    void malformedAllelesFailBeforePublication(String value) {
        assertThrows(IOException.class, () -> compare("HLA-A\tS\t"+value+"\t01:02\n", CALL));
        assertFalse(Files.exists(output()));
    }

    @ParameterizedTest
    @ValueSource(strings={"HLA-A\tS\t01:01\t02:01 2\n","HLA-A\tS\t01:01 4\t02:01 61\n",
            "HLA-A\tS\t01:01 -2\t02:01 0\n","HLA-A\tS\t<UNKNOWN> 3\t02:01 1\n",
            "HLA-A\tS\t01:01 10\t02:01 20\nHLA-A\tS\t01:01 10\t02:01 20\n",
            "HLA-A\tS\t01:01 2\n","C4A\tS\t01:01 2\t01:02 3\n"})
    void malformedOrDuplicatePredictionsFailBeforePublication(String calls) {
        assertThrows(IOException.class, () -> compare(BASE,calls));
        assertFalse(Files.exists(output()));
    }
}
