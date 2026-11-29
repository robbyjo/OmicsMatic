/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics.contact;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.omics.contact.JuicerMapResolution.*;

class JuicerMapResolutionTest {
    private static final Limits LIMITS = new Limits(10000, 1000, 1000000, 1024, 10000);
    private static final Map<String,Long> REFS = Map.of("chr1", 500000L, "chr2", 500000L);
    private static String pair(String chr1,long position1,int frag1,String chr2,long position2,int frag2,int mapq1,int mapq2) {
        return "0 " + chr1 + " " + position1 + " " + frag1 + " 16 " + chr2 + " " + position2 + " " + frag2 + " " + mapq1 + " 1M A " + mapq2 + " 1M T r/1 r/2\n";
    }
    private static Coverage merged(String text) throws IOException { return fromMergedNodups(new StringReader(text), REFS, LIMITS); }
    private static Coverage cached(String text) throws IOException { return readCoverage(new StringReader(text), REFS, LIMITS); }
    @Test void literalReferencesAreNotRenamedOrCollapsed() throws Exception {
        var refs = readChromosomeSizes(new StringReader("chr1 50\n1\t100\n"), LIMITS);
        assertEquals(List.of("chr1", "1"), new ArrayList<>(refs.keySet())); assertEquals(150, genomeSize(refs));
        assertThrows(IOException.class, () -> readChromosomeSizes(new StringReader("chr1 50\nchr1 60\n"), LIMITS));
    }
    @Test void countsTwoEndpointsAndRetainsRepeatedContacts() throws Exception {
        String row = pair("chr1", 49, 0, "chr2", 50, 1, 1, 255); var coverage = merged(row + row);
        assertEquals(List.of(new Bin("chr1", 0, 2), new Bin("chr2", 50, 2)), coverage.bins()); assertEquals(2, coverage.retainedPairs());
    }
    @Test void doesNotSubtractOneAtExactFiftyBaseBoundaries() throws Exception {
        var coverage = merged(pair("chr1", 50, 0, "chr2", 500000, 1, 60, 60));
        assertEquals(List.of(new Bin("chr1", 50, 1), new Bin("chr2", 500000, 1)), coverage.bins());
    }
    @Test void equalFragmentIdsAreExcludedEvenAcrossChromosomes() throws Exception {
        var coverage = merged(pair("chr1", 1, 7, "chr2", 2, 7, 60, 60));
        assertTrue(coverage.bins().isEmpty()); assertEquals(1, coverage.filteredPairs());
    }
    @Test void bothMapqsMustBePositiveAndFilteredUnmappedCoordinatesAreNotInvented() throws Exception {
        var coverage = merged(pair("unknown", 0, 0, "chr2", 2, 1, 0, 60) + pair("chr1", 1, 0, "unknown", 0, 1, 60, 0));
        assertEquals(2, coverage.filteredPairs()); assertEquals(0, coverage.retainedPairs());
    }
    @Test void sourceNumericZeroChromosomesRemainExcluded() throws Exception {
        var refs = Map.of("0", 100L, "0.0", 100L, "chr1", 100L);
        var coverage = fromMergedNodups(new StringReader(pair("0", 1, 0, "chr1", 2, 1, 60, 60) + pair("0.0", 1, 0, "chr1", 2, 1, 60, 60)), refs, LIMITS);
        assertEquals(2, coverage.zeroChromosomePairs()); assertTrue(coverage.bins().isEmpty());
    }
    @Test void includedUnknownChromosomesAndOutOfReferencePositionsFail() {
        assertThrows(IOException.class, () -> merged(pair("unknown", 1, 0, "chr2", 1, 1, 60, 60)));
        assertThrows(IOException.class, () -> merged(pair("chr1", 500001, 0, "chr2", 1, 1, 60, 60)));
    }
    @Test void requiresCompleteLongFormatRatherThanGuessingMapqColumns() {
        assertThrows(IOException.class, () -> merged("0 chr1 1 0 16 chr2 2 1 60\n"));
        assertThrows(IOException.class, () -> merged(pair("chr1", 1, 0, "chr2", 2, 1, 60, 60).replace("0 chr1", "1 chr1")));
    }
    @Test void cachedRowsKeepTheirMultiplicityAtFiftyBaseResolution() throws Exception {
        var coverage = cached("chr1 0 1000\nchr1 0 1000\n"); assertTrue(coverage.duplicateRowsRetained());
        var result = search(coverage, 100, LIMITS); assertEquals(50, result.resolution()); assertEquals(2, result.evaluations().get(0).qualifyingBins());
    }
    @Test void duplicateCachedRowsAreSummedOnlyDuringCoarsening() throws Exception {
        var coverage = cached("chr1 0 500\nchr1 0 500\n"); var result = search(coverage, 1000, LIMITS);
        assertEquals(350, result.resolution()); assertEquals(0, result.evaluations().get(0).qualifyingBins()); assertEquals(1, result.evaluations().get(1).qualifyingBins());
    }
    @Test void thresholdPreservesTwoFloorsAndInclusiveOneThousand() throws Exception {
        var result = search(cached("chr1 0 1000\n"), 149, LIMITS);
        assertEquals(50, result.resolution()); assertEquals(new Evaluation(50, 2, 1, 1, false), result.evaluations().get(0));
    }
    @Test void preservesOriginalJumpAndRoundedBinaryPathWithoutExtraReevaluation() throws Exception {
        var bins = new ArrayList<Bin>(); for (int i = 0; i < 100; i++) bins.add(new Bin("chr1", 10000L * i, 1000));
        var result = search(new Coverage(bins, 100, 0, 0, 0, false), 1000000, LIMITS);
        assertEquals(7900, result.resolution());
        assertEquals(List.of(50L,1050L,2050L,3050L,4050L,5050L,6050L,7050L,8050L,7550L,7800L,7950L,7900L,7850L), result.evaluations().stream().map(Evaluation::binSize).toList());
    }
    @Test void emptyAwkCountsWithholdInsteadOfSubstitutingZero() throws Exception {
        var failure = assertThrows(SearchFailure.class, () -> search(cached("chr1 0 999\n"), 1000000, LIMITS));
        assertEquals(2, failure.evaluations().size()); assertTrue(failure.evaluations().get(1).sourceAwkCountWouldBeEmpty()); assertTrue(failure.getMessage().contains("empty"));
    }
    @Test void zeroThresholdCannotProduceACompletedQcEstimate() throws Exception {
        var failure = assertThrows(SearchFailure.class, () -> search(cached("chr1 0 1000\n"), 50, LIMITS));
        assertTrue(failure.getMessage().contains("zero")); assertEquals(0, failure.evaluations().get(0).threshold());
    }
    @Test void entirelyFilteredOrEmptyCoverageDoesNotProduceAnEstimate() throws Exception {
        assertThrows(IOException.class, () -> cached("")); var coverage = merged(pair("chr1", 1, 0, "chr2", 2, 0, 60, 60));
        assertThrows(SearchFailure.class, () -> search(coverage, 1000000, LIMITS));
    }
    @Test void malformedSourceCoordinatesAndCountsAreRejected() {
        for (String row : List.of("chr1 1 1000\n", "chr1 0 0\n", "chr1 0 NaN\n", "chr1 0 2147483648\n", "chr1 -50 1000\n", "chr1 0 1 extra\n", "\n")) assertThrows(IOException.class, () -> cached(row), row);
    }
    @Test void wholeInputRowAndGroupCapacitiesCannotAdmitAPrefix() {
        var rowLimit = new Limits(1, 10, 100000, 1024, 1000);
        assertThrows(IOException.class, () -> readCoverage(new StringReader("chr1 0 1000\nchr1 50 1000\n"), REFS, rowLimit));
        var groupLimit = new Limits(10, 1, 100000, 1024, 1000);
        assertThrows(IOException.class, () -> fromMergedNodups(new StringReader(pair("chr1", 1, 0, "chr2", 2, 1, 60, 60)), REFS, groupLimit));
    }
    @Test void wholeDecodedCharacterAndLineCapacitiesAreEnforced() {
        assertThrows(IOException.class, () -> readCoverage(new StringReader("chr1 0 1000\n"), REFS, new Limits(10, 10, 5, 1024, 1000)));
        assertThrows(IOException.class, () -> readCoverage(new StringReader("chr1 0 1000\n"), REFS, new Limits(10, 10, 100000, 5, 1000)));
    }
    @Test void incompleteSearchRetainsItsTraceAndWithholdsEstimate() throws Exception {
        var failure = assertThrows(SearchFailure.class, () -> search(cached("chr1 0 1000\n"), 1000000, new Limits(100, 100, 100000, 1024, 1)));
        assertEquals(1, failure.evaluations().size()); assertTrue(failure.getMessage().contains("capacity"));
    }
    @Test void crlfAndFinalUnterminatedLineKeepEveryRow() throws Exception {
        assertEquals(2, cached("chr1 0 1000\r\nchr2 50 1000").inputRows());
    }
    @Test void invalidGenomeSizesAndNativeBinObjectsAreRejected() throws Exception {
        Coverage coverage = cached("chr1 0 1000\n");
        assertThrows(IOException.class, () -> search(coverage, 49, LIMITS)); assertThrows(IOException.class, () -> search(coverage, MAXIMUM_EXACT_AWK_INTEGER + 1, LIMITS));
        assertThrows(IOException.class, () -> search(new Coverage(List.of(new Bin("chr1", 1, 1000)), 1, 0, 0, 0, false), 1000, LIMITS));
    }
}
