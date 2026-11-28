/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class CaddPredictionPostprocessingTest {
    static final String HEADER = "#Chrom\tPos\tRef\tAlt\tType\tConsequence\tGrantham\tPolyPhenCat\tPolyPhenVal\tSIFTcat\tSIFTval\n";
    static String row(String position, String consequence) { return "1\t" + position + "\tA\tC\tSNV\t" + consequence + "\tNA\tNA\tNA\tNA\tNA\n"; }
    static CaddCalibration table() throws IOException { return CaddCalibration.read(new StringReader("0 -10\n10 0\n20 2\n30 10\n"), 10, 100); }
    static CaddPredictionPostprocessing.Limits limits() { return new CaddPredictionPostprocessing.Limits(1000000, 1000000, 10000, new CaddConsequenceHierarchy.Limits(1000000, 100000, 10000, 1000)); }
    record Result(String text, CaddPredictionPostprocessing.Statistics statistics) { }
    static Result run(String annotations, String tokens, long rows, boolean include) throws IOException {
        var output = new StringBuilder(); var stats = CaddPredictionPostprocessing.score(new StringReader(annotations), new StringReader(tokens), table(), output, rows, 11, include, limits()); return new Result(output.toString(), stats);
    }
    @Test void retainsEveryAnnotationWhileApplyingConsequencePriority() throws Exception {
        String a = row("1", "OTHER"), b = row("1", "SYNONYMOUS");
        var result = run(HEADER + a + b, "9\n-1\n", 2, true);
        assertEquals(HEADER.stripTrailing() + "\tRawScore\tPHRED\n" + a.stripTrailing() + "\t-1.000000\t10\n" + b.stripTrailing() + "\t-1.000000\t10\n", result.text());
        assertEquals(2, result.statistics().annotationRows()); assertEquals(2, result.statistics().outputRows()); assertEquals(1, result.statistics().hierarchy().consecutiveGroups());
    }
    @Test void scoresOnlyUsesAdjacentUniqAfterEveryAnnotationParticipates() throws Exception {
        var result = run(HEADER + row("1", "OTHER") + row("1", "SYNONYMOUS"), "9\n-1\n", 2, false);
        assertEquals("#Chrom\tPos\tRef\tAlt\tRawScore\tPHRED\n1\t1\tA\tC\t-1.000000\t10\n", result.text());
        assertEquals(2, result.statistics().hierarchy().outputRows()); assertEquals(1, result.statistics().outputRows()); assertEquals(1, result.statistics().collapsedAdjacentScoreRows());
    }
    @Test void rejectsScoredTargetsAndChangedAnnotationSchemas() {
        assertThrows(IOException.class, () -> run(HEADER.replace("SIFTval", "RawScore") + row("1", "OTHER"), "1\n", 1, true));
        assertThrows(IOException.class, () -> run(HEADER.replace("SIFTval", "PHRED") + row("1", "OTHER"), "1\n", 1, true));
        assertThrows(IOException.class, () -> run(HEADER + "1\t1\tA\tC\tSNV\tOTHER\n", "1\n", 1, true));
        assertThrows(IOException.class, () -> run(HEADER.replace("#Chrom", "Chrom") + row("1", "OTHER"), "1\n", 1, true));
    }
    @Test void completeRowsAndTokensMustAgreeIncludingExplicitEmptyEvidence() throws Exception {
        assertThrows(IOException.class, () -> run(HEADER + row("1", "OTHER"), "", 1, true));
        assertThrows(IOException.class, () -> run(HEADER + row("1", "OTHER"), "1\n2\n", 1, true));
        assertThrows(IOException.class, () -> run(HEADER + row("1", "OTHER") + row("2", "OTHER"), "1\n", 1, true));
        assertThrows(IOException.class, () -> run(HEADER, "", 1, true));
        var empty = run(HEADER, "", 0, true); assertEquals(0, empty.statistics().annotationRows()); assertEquals(0, empty.statistics().outputRows()); assertTrue(empty.text().endsWith("RawScore\tPHRED\n"));
    }
    @Test void wholeSourceOutputAndGroupCapacitiesRefuseTruncatedSuccess() throws Exception {
        var source = new CaddPredictionPostprocessing.Limits(5, 100000, 100, limits().hierarchy());
        var output = new CaddPredictionPostprocessing.Limits(100000, 5, 100, limits().hierarchy());
        var group = new CaddPredictionPostprocessing.Limits(100000, 100000, 100, new CaddConsequenceHierarchy.Limits(100000, 100000, 10000, 1));
        for (var bound : List.of(source, output, group)) assertThrows(IOException.class, () -> CaddPredictionPostprocessing.score(new StringReader(HEADER + row("1", "OTHER") + row("1", "SYNONYMOUS")), new StringReader("1\n2\n"), table(), new StringBuilder(), 2, 11, true, bound));
    }
    @Test void nonfiniteScoresFailAndFiniteNegativeZeroRemainsLiteral() throws Exception {
        for (String token : List.of("NaN", "inf", "-inf", "NA")) assertThrows(IOException.class, () -> run(HEADER + row("1", "OTHER"), token + "\n", 1, true));
        assertTrue(run(HEADER + row("1", "OTHER"), "-0.0\n", 1, false).text().endsWith("-0.000000\t10\n"));
    }
    @Test void phredUsesUnroundedRawScoreBeforeSixDecimalSerialization() throws Exception {
        String result = run(HEADER + row("1", "OTHER") + row("2", "OTHER"), "0.00000004\n2.00000004\n", 2, false).text();
        assertTrue(result.contains("1\t1\tA\tC\t0.000000\t20\n")); assertTrue(result.endsWith("1\t2\tA\tC\t2.000000\t30\n"));
    }
    @Test void repeatedNonconsecutiveKeysAreNotGloballyDeduplicated() throws Exception {
        var result = run(HEADER + row("01", "OTHER") + row("2", "OTHER") + row("01", "OTHER"), "1\n2\n1\n", 3, false);
        assertEquals(3, result.statistics().outputRows()); assertEquals(0, result.statistics().collapsedAdjacentScoreRows()); assertEquals(3, result.statistics().hierarchy().consecutiveGroups());
    }
    @Test void sourceAppendWhitespaceAndOpaqueCharactersRoundTripWithoutClosingReaders() throws Exception {
        class Owned extends StringReader { boolean closed; Owned(String s) { super(s); } public void close() { closed = true; super.close(); } }
        String body = row("1", "OTHER").replace("\tNA\tNA\tNA\tNA\tNA", "\tcafé\tNA\tNA\tNA\tNA");
        var annotations = new Owned((HEADER + body).replace("\n", "\r\n")); var tokens = new Owned("1\r\n"); var output = new StringBuilder();
        var stats = CaddPredictionPostprocessing.score(annotations, tokens, table(), output, 1, 11, true, limits());
        assertTrue(output.toString().contains("café")); assertFalse(output.toString().contains("\r")); assertFalse(annotations.closed); assertFalse(tokens.closed); assertEquals(1, stats.annotationRows());
    }
}
