/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class ArchaealRrnaTest {
    @TempDir Path dir;
    private static final String HEADER = "##gff-version 3\n";
    private static final String COMPLETE = "ctg.1\tbarrnap:0.9\trRNA\t1\t119\t2.1e-30\t-\t.\t"
            + "Name=5S_rRNA;product=5S ribosomal RNA";
    private static final String PARTIAL = "ctg.2\tbarrnap:0.9\trRNA\t501\t1500\t5.8e-242\t+\t.\t"
            + "Name=16S_rRNA;product=16S ribosomal RNA (partial);note=aligned only 63 percent of the 16S ribosomal RNA";
    private static final String LARGE = "ctg.2\tbarrnap:0.9\trRNA\t1501\t4732\t0\t+\t.\t"
            + "Name=23S_rRNA;product=23S ribosomal RNA";
    private static final Map<String,Long> CONTIGS = Map.of("ctg.1", 119L, "ctg.2", 4732L);
    private final List<String> warnings = new ArrayList<>();

    private List<ArchaealRrna.Hit> parse(String content) throws IOException {
        var input = Files.writeString(dir.resolve("arc.gff"), content);
        return ArchaealRrna.parse(input, CONTIGS, warnings);
    }

    @Test void parsesInclusiveCoordinatesBothStrandsAndAllArchaealTypes() throws IOException {
        List<ArchaealRrna.Hit> hits = parse(HEADER + COMPLETE + "\n" + PARTIAL + "\n" + LARGE + "\n");
        assertEquals(List.of(
                new ArchaealRrna.Hit("ctg.1", 1, 119, "-", "5S", false, "2.1e-30"),
                new ArchaealRrna.Hit("ctg.2", 501, 1500, "+", "16S", true, "5.8e-242"),
                new ArchaealRrna.Hit("ctg.2", 1501, 4732, "+", "23S", false, "0")), hits);
        assertThrows(UnsupportedOperationException.class, hits::clear);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("1 partial")));
    }

    @Test void keepsCompressedInputAndPreservesScoreText() throws IOException {
        Path file = dir.resolve("features.gff.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write((HEADER + "# comment\n" + COMPLETE.replace("2.1e-30", "1.00E-320"))
                    .replace("\n", "\r\n").getBytes(StandardCharsets.UTF_8));
        }
        var hits = ArchaealRrna.parse(file, CONTIGS, warnings);
        assertEquals("1.00E-320", hits.get(0).score());
        assertTrue(warnings.isEmpty());
    }

    @Test void missingScoreDoesNotBecomeZero() throws IOException {
        var hits = parse(HEADER + COMPLETE.replace("2.1e-30", "."));
        assertEquals(".", hits.get(0).score());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("missing score")));
    }

    @Test void headerAloneRequiresConfirmationFromRunLog() throws IOException {
        assertTrue(parse(HEADER).isEmpty());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("WARNING") && w.contains("zero") && w.contains("log")));
    }

    @Test void repeatedCallsStayVisibleAndDistinctFromOtherOverlaps() throws IOException {
        var hits = parse(HEADER + COMPLETE + "\n" + COMPLETE + "\n" + COMPLETE.replace("\t-\t", "\t+\t"));
        assertEquals(3, hits.size());
        assertEquals(hits.get(0), hits.get(1));
        assertNotEquals(hits.get(0), hits.get(2));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("1 repeated")));
    }

    @Test void usesLongContigLengthsAtRightBoundary() throws IOException {
        String call = COMPLETE.replace("\t1\t119\t", "\t2147483648\t2147483766\t");
        Path file = Files.writeString(dir.resolve("big.gff"), HEADER + call);
        var hits = ArchaealRrna.parse(file, Map.of("ctg.1", 2147483766L), warnings);
        assertEquals(2147483648L, hits.get(0).start());
        assertEquals(2147483766L, hits.get(0).end());
    }

    @Test void validatesPartialPercentByInclusiveLengthAndTruncation() throws IOException {
        // Fifty 5S bases give 42 percent. Forty-nine would give 41 percent.
        String call = COMPLETE.replace("\t1\t119\t", "\t70\t119\t")
                + " (partial);note=aligned only 42 percent of the 5S ribosomal RNA";
        assertTrue(parse(HEADER + call).get(0).partial());
        assertThrows(IOException.class, () -> parse(HEADER + call.replace("42 percent", "41 percent")));
        String large = LARGE.replace("\t4732\t", "\t2500\t")
                + " (partial);note=aligned only 30 percent of the 23S ribosomal RNA";
        assertTrue(parse(HEADER + large).get(0).partial());
    }

    @Test void missingGenomeOrReportCannotBecomeAZeroCount() throws IOException {
        assertThrows(NoSuchFileException.class, () -> ArchaealRrna.parse(dir.resolve("missing.gff"), CONTIGS, warnings));
        Path input = Files.writeString(dir.resolve("empty.gff"), HEADER);
        assertThrows(IOException.class, () -> ArchaealRrna.parse(input, Map.of(), warnings));
        assertTrue(warnings.isEmpty());
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "##gff-version 2\n", "##gff-version 3\n##gff-version 3\n",
            "##gff-version 3\n##FASTA\n>ctg.1\nACGT", "# comment only", "##gff-version 3\n\n",
            "##gff-version 3\nERROR: nhmmer failed", COMPLETE})
    void rejectsEmptyConcatenatedAndUnexpectedFormats(String content) {
        assertThrows(IOException.class, () -> parse(content));
        assertTrue(warnings.isEmpty());
    }

    @ParameterizedTest
    @ValueSource(strings = {"0", "-1", "01", "1.0", "+1", "120", " 1", "", "9223372036854775808"})
    void rejectsInvalidStartOrReversedRange(String start) {
        assertThrows(IOException.class, () -> parse(HEADER + COMPLETE.replace("\t1\t119", "\t" + start + "\t119")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"0", "120", "-1", ".", "119 ", "119.0", "", "9223372036854775808"})
    void rejectsInvalidOrOutOfRangeEnd(String end) {
        assertThrows(IOException.class, () -> parse(HEADER + COMPLETE.replace("\t119\t", "\t" + end + "\t")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "-1", "NaN", "Inf", "Infinity", "1e309", "1e-", "1.5d", "1 ", "0x1p-12", "2,2e-31"})
    void rejectsInvalidEvalues(String score) {
        assertThrows(IOException.class, () -> parse(HEADER + COMPLETE.replace("2.1e-30", score)));
    }

    @ParameterizedTest
    @ValueSource(strings = {"ctg.1=ctg.3", "ctg.1=CTG.1", "ctg.1=ctg.1 ", "barrnap:0.9=barrnap:1.0",
            "barrnap:0.9=prokka", "\trRNA\t=\ttRNA\t", "\t-\t=\t.\t", "\t.\t=\t0\t",
            "5S_rRNA=18S_rRNA", "5S_rRNA=23S_rRNA", "5S ribosomal RNA=23S ribosomal RNA",
            "Name=ID", "product=note", ";product=;Name", "ribosomal RNA=ribosomal RNA (partial)"})
    void rejectsCorruptedColumnsWithoutReportingPartialCounts(String replacement) {
        String[] pair = replacement.split("=", 2);
        String altered = COMPLETE.replace(pair[0], pair[1]);
        assertNotEquals(COMPLETE, altered);
        var error = assertThrows(IOException.class, () -> parse(HEADER + PARTIAL + "\n" + altered));
        assertTrue(error.getMessage().contains("line 3"));
        assertTrue(warnings.isEmpty());
    }

    @Test void rejectsMalformedPartialNotesAndExtraColumns() {
        for (String bad : List.of(PARTIAL.replace("63 percent", "64 percent"),
                PARTIAL.replace("of the 16S", "of the 5S"), PARTIAL.replace(" (partial)", ""),
                PARTIAL.replace(";note=", ";conflict="), PARTIAL + ";Name=16S_rRNA",
                COMPLETE + "\t", COMPLETE + ";", COMPLETE.substring(0, COMPLETE.indexOf(";product="))))
            assertThrows(IOException.class, () -> parse(HEADER + bad), bad);
    }
}
