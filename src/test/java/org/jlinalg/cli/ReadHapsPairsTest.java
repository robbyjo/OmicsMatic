/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReaderFactory;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.jlinalg.cli.ReadHapsPairs.Marker;
import org.jlinalg.cli.ReadHapsPairs.Pair;
import org.jlinalg.cli.ReadHapsPairs.Settings;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class ReadHapsPairsTest {
    private static final String CONTIG = "chr20";
    private static final Settings SETTINGS = new Settings(30, 30, 10);
    private final SAMFileHeader header = new SAMFileHeader();
    @TempDir Path dir;

    @BeforeEach void setup() {
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new SAMSequenceRecord(CONTIG, 5000));
        header.addSequence(new SAMSequenceRecord("chr21", 5000));
        var group = new SAMReadGroupRecord("lane");
        group.setSample("sample");
        header.addReadGroup(group);
    }

    // Fixture locations use one-based SAM coordinates.
    private static Marker marker(int pos) {
        return new Marker(pos - 1, "m" + pos, 'A', 'C');
    }

    private SAMRecord read(String name, int pos, String seq, int flags) {
        var read = new SAMRecord(header);
        read.setReadName(name);
        read.setReferenceName(CONTIG);
        read.setAlignmentStart(pos);
        read.setFlags(flags);
        read.setMateReferenceName(CONTIG);
        read.setMateAlignmentStart(pos);
        read.setReadString(seq);
        read.setBaseQualityString("?".repeat(seq.length())); // Phred 30
        read.setCigarString(seq.length() + "M");
        read.setMappingQuality(30);
        read.setAttribute("RG", "lane");
        return read;
    }

    private void scan(List<Marker> markers, List<SAMRecord> reads, ReadHapsPairs.Sink sink) throws IOException {
        Path bam = Files.createTempFile(dir, "indexed", ".bam");
        var factory = new SAMFileWriterFactory().setCreateIndex(true).setCreateMd5File(false);
        try (var out = factory.makeBAMWriter(header, true, bam)) {
            for (SAMRecord read : reads) out.addAlignment(read);
        }
        try (var in = SamReaderFactory.makeDefault().open(bam)) {
            assertTrue(in.hasIndex());
            ReadHapsPairs.scan(in, CONTIG, markers, SETTINGS, sink);
        }
    }

    private List<Pair> pairs(List<Marker> markers, SAMRecord... reads) throws IOException {
        var result = new ArrayList<Pair>();
        scan(markers, Arrays.asList(reads), result::add);
        return result;
    }

    @Test void oneBaseReadAtFirstReferencePositionIsIncluded() throws IOException {
        var result = pairs(List.of(marker(1), marker(2)),
                read("start", 1, "C", 99), read("start", 2, "C", 147));
        assertEquals(List.of(new Pair("m1", "m2", 1, 0, 0, false)), result);
    }

    @Test void inclusiveMateWindowStrictExpiryAndUnexpiredTail() throws IOException {
        var markers = List.of(marker(10), marker(20), marker(21));
        SAMRecord first = read("exact", 10, "A", 99);
        SAMRecord second = read("exact", 20, "C", 147);
        assertEquals(List.of(new Pair("m10", "m20", 0, 1, 0, false)), pairs(markers, first, second));
        var rows = pairs(markers, first, read("late", 10, "A", 99), second,
                read("tail", 20, "C", 99), read("tail", 21, "C", 147),
                read("late", 21, "A", 147));
        assertEquals(List.of(new Pair("m10", "m20", 0, 1, 0, true),
                new Pair("m20", "m21", 1, 0, 0, false)), rows);
        SAMRecord another = read("another", 30, "A", 99);
        another.setReferenceName("chr21");
        assertFalse(pairs(markers, first, second, another).get(0).included());
    }

    @Test void filtersByReadAndByBaseAndCountsEachAlleleClass() throws IOException {
        var first = new ArrayList<SAMRecord>();
        var second = new ArrayList<SAMRecord>();
        for (String calls : List.of("AA", "CC", "AC", "CA", "AN", "GC")) {
            first.add(read(calls, 10, calls.substring(0, 1), 99));
            second.add(read(calls, 11, calls.substring(1), 147));
        }
        for (int flag : new int[]{99 | 0x400, 99 | 0x200, 97, 147}) {
            first.add(read("flags" + flag, 10, "A", flag));
            second.add(read("flags" + flag, 11, "A", 147));
        }
        first.add(read("map", 10, "A", 99));
        var lowMap = read("map", 11, "A", 147);
        lowMap.setMappingQuality(29);
        second.add(lowMap);
        var lowBase = read("base", 10, "A", 99);
        lowBase.setBaseQualityString(">");
        first.add(lowBase);
        second.add(read("base", 11, "A", 147));
        var clipped = read("clip", 10, "AA", 99);
        clipped.setCigarString("1M1S");
        first.add(clipped);
        second.add(read("clip", 11, "A", 147));
        first.addAll(second);
        first.add(read("advance", 21, "A", 99 | 0x100));
        var result = new ArrayList<Pair>();
        scan(List.of(marker(10), marker(11)), first, result::add);
        assertEquals(List.of(new Pair("m10", "m11", 2, 2, 2, true)), result);
    }

    @Test void secondaryCanConsumeButCannotOpenAMatchAndSupplementaryCanContribute() throws IOException {
        var result = pairs(List.of(marker(10), marker(11)),
                read("used", 10, "A", 99), read("skip", 10, "C", 99 | 0x100),
                read("skip", 10, "A", 99), read("extra", 10, "C", 99 | 0x800),
                read("used", 11, "A", 147 | 0x100), read("used", 11, "A", 147),
                read("skip", 11, "A", 147), read("extra", 11, "A", 147));
        assertEquals(List.of(new Pair("m10", "m11", 1, 1, 0, false)), result);
    }

    @Test void countsStrictlyIncreasingCombinationsAcrossOverlappingReadsWithoutDeduplication() throws IOException {
        var result = pairs(List.of(marker(10), marker(11), marker(12), marker(13), marker(14)),
                read("overlap", 10, "AAC", 99), read("overlap", 11, "CAA", 147));
        assertEquals(List.of(
                new Pair("m10", "m11", 1, 1, 0, false),
                new Pair("m10", "m12", 1, 1, 0, false),
                new Pair("m10", "m13", 1, 0, 0, false),
                new Pair("m11", "m12", 1, 2, 0, false),
                new Pair("m11", "m13", 1, 1, 0, false),
                new Pair("m12", "m13", 1, 1, 0, false)), result);
    }

    @Test void earlierDiscoveredOriginCanBlockExpiryOfAnOlderMarker() throws IOException {
        var far = read("far", 10, "A".repeat(12), 99);
        far.setBaseQualityString("!".repeat(10) + "??");
        var skip = read("far", 10, "A", 147);
        skip.setBaseQualityString("!");
        var result = pairs(List.of(marker(10), marker(11), marker(20), marker(21)), far, skip,
                read("near", 10, "A", 99), read("near", 11, "C", 147),
                read("advance", 25, "A", 99));
        assertEquals(List.of(new Pair("m20", "m21", 1, 0, 0, false),
                new Pair("m10", "m11", 0, 1, 0, false)), result);
    }

    @Test void longReadsRequireAnOccupiedSearchBinEvenIfTheyCoverLaterMarkers() throws IOException {
        SAMRecord left = read("long", 150, "A".repeat(400), 99);
        SAMRecord right = read("long", 151, "C", 147);
        assertTrue(pairs(List.of(marker(401), marker(402)), left, right).isEmpty());
        assertEquals(List.of(new Pair("m401", "m402", 1, 0, 0, false)),
                pairs(List.of(marker(120), marker(401), marker(402)), left, right));
    }

    @Test void capsPendingNamesInInsertionOrder() throws IOException {
        var reads = new ArrayList<SAMRecord>();
        for (int i = 0; i <= 10_000; i++) reads.add(read("r" + i, 10, "A", 99));
        reads.add(read("r1", 11, "C", 147));
        reads.add(read("r0", 11, "A", 147));
        var result = new ArrayList<Pair>();
        scan(List.of(marker(10), marker(11)), reads, result::add);
        assertEquals(List.of(new Pair("m10", "m11", 0, 1, 0, false)), result);
    }

    @Test void usesFirstFiveHundredPassingCallsAcrossBothMates() throws IOException {
        var markers = new ArrayList<Marker>();
        for (int pos = 10; pos <= 510; pos++) markers.add(marker(pos));
        int[] total = {0};
        scan(markers, List.of(read("dense", 10, "A".repeat(500), 99),
                read("dense", 11, "C".repeat(500), 147)), pair -> {
            assertNotEquals("m510", pair.second());
            assertEquals(1, pair.parity());
            total[0]++;
        });
        assertEquals(500 * 499 / 2, total[0]);
    }

    @Test void missingQualitiesAndSinkFailuresDoNotReturnSuccessfulCounts() throws IOException {
        var markers = List.of(marker(10), marker(11));
        SAMRecord missing = read("private", 10, "A", 99);
        missing.setBaseQualities(SAMRecord.NULL_QUALS);
        var e = assertThrows(IOException.class, () -> pairs(markers, missing, read("private", 11, "C", 147)));
        assertFalse(e.getMessage().contains("private"));
        var failure = new IOException("sink unavailable");
        assertSame(failure, assertThrows(IOException.class, () ->
                scan(markers, List.of(read("a", 10, "C", 99), read("a", 11, "C", 147)),
                        pair -> { throw failure; })));
    }
}
