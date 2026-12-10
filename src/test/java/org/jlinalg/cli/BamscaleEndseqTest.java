/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import htsjdk.samtools.*;
import org.jlinalg.genetics.BigWigSignal;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.Collectors;
import static org.junit.jupiter.api.Assertions.*;

class BamscaleEndseqTest {
    @TempDir Path temp;
    record Alignment(String chrom, int start, int flags, int mapq, String cigar, String name) {}

    private Path bam(Alignment... rows) throws Exception {
        var header = new SAMFileHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new SAMSequenceRecord("chr1", 503));
        header.addSequence(new SAMSequenceRecord("chr2", 100));
        header.addSequence(new SAMSequenceRecord("chrM", 100));
        Path path = Files.createTempFile(temp, "input", ".bam");
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header, true, path.toFile())) {
            for (var row : rows) {
                var r = new SAMRecord(header);
                r.setReadName(row.name);
                r.setFlags(row.flags);
                r.setReferenceName(row.chrom);
                r.setAlignmentStart(row.start);
                r.setMappingQuality(row.mapq);
                r.setCigarString(row.cigar);
                int width = TextCigarCodec.decode(row.cigar).getReadLength();
                r.setReadString("A".repeat(width));
                r.setBaseQualityString("I".repeat(width));
                writer.addAlignment(r);
            }
        }
        return path;
    }

    private Path run(Path bam, String label, String mode, int status, String... flags) {
        Path dest = temp.resolve(label);
        var args = new ArrayList<>(List.of("--bam", bam.toString(), "--mode", mode, "--out", dest.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log);
        assertEquals(status, BamscaleEndseq.run(args.toArray(String[]::new), stream, stream), log::toString);
        return dest;
    }

    private static Map<String,String> metrics(Path dir) throws Exception {
        return Files.readAllLines(dir.resolve("summary.tsv")).stream().skip(1)
            .map(line -> line.split("\t")).collect(Collectors.toMap(pair -> pair[0], pair -> pair[1]));
    }

    private static double at(Path dir, String track, int position) throws Exception {
        var data = BigWigSignal.read(dir.resolve(track + ".bw"), 2_000_000, 1_000_000, 16_777_216);
        return data.segments().stream().filter(s -> s.chromosome().equals("chr1") &&
            s.start() <= position && position < s.end()).mapToDouble(s -> s.value()).findFirst().orElse(Double.NaN);
    }

    @Test void authorUsesWholeLibraryBedSpanAndPublishedFlagSelection() throws Exception {
        var file = bam(new Alignment("chr1", 1, 0, 60, "4M", "r1"),
            new Alignment("chr1", 3, 0x410, 60, "2M3D2M", "duplicateReverse"),
            new Alignment("chr1", 18, 0x800, 3, "2M", "supplementaryOutside"),
            new Alignment("chr1", 24, 0, 2, "1M", "low"),
            new Alignment("chr1", 41, 0, 60, "3M", "blacklisted"),
            new Alignment("chr1", 55, 0, 60, "1M", "random-name"),
            new Alignment("chrM", 5, 0, 60, "3M", "mito"));
        Path blacklist = temp.resolve("exclude.bed");
        Files.writeString(blacklist, "chr1\t42\t45\n");
        Path out = run(file, "author", "author", 0, "--blacklist", blacklist.toString(), "--region", "chr1:1-8");
        assertEquals("3", metrics(out).get("retained"));
        assertEquals("3", metrics(out).get("minimum_mapq"));
        assertEquals("1", metrics(out).get("mapq"));
        assertEquals("2", metrics(out).get("name_filter"));
        assertEquals("1", metrics(out).get("blacklist"));
        assertEquals(333333.0, at(out, "positive", 1));
        assertEquals(333333.0, at(out, "negative", 6)); // in the deletion of the BED6 span
        assertTrue(Double.isNaN(at(out, "positive", 0)));
        assertTrue(Double.isNaN(at(out, "negative", 8)));
    }

    @Test void originalCigarIgnoresEqAndXAndFlipsSingleEndStrands() throws Exception {
        var file = bam(new Alignment("chr1", 4, 0, 60, "2M2D2M", "forward"),
            new Alignment("chr1", 16, 16, 60, "2=1X4M", "reverse"),
            new Alignment("chr1", 32, 0x400, 60, "3M", "duplicate"),
            new Alignment("chr2", 1, 0, 0, "3M", "otherChromosome"));
        Path out = run(file, "upstream", "bamscale", 0, "--binsize", "1");
        assertEquals("3", metrics(out).get("retained"));
        assertEquals("1", metrics(out).get("flags"));
        assertEquals(333333.34375, at(out, "negative", 3));
        assertEquals(0.0, at(out, "negative", 5));
        assertEquals(333333.34375, at(out, "negative", 7));
        assertEquals(333333.34375, at(out, "positive", 15));
        assertEquals(0.0, at(out, "positive", 19));
        assertTrue(Double.isNaN(at(out, "negative", 30)));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("= and X"));
    }

    @Test void partialChromosomeTailAndRegionalZeroArePreserved() throws Exception {
        var file = bam(new Alignment("chr1", 11, 16, 60, "5M", "r1"),
            new Alignment("chr1", 496, 16, 60, "5M", "lastFullBin"));
        Path out = run(file, "binned", "bamscale", 0, "--binsize", "10");
        assertEquals(250000.0, at(out, "positive", 10));
        assertEquals(0.0, at(out, "positive", 249));
        assertTrue(Double.isNaN(at(out, "positive", 250)));
        assertTrue(Double.isNaN(at(out, "positive", 496)));
        Path region = run(file, "roi", "bamscale", 0, "--binsize", "10", "--region", "chr1:235-245");
        assertEquals("2", metrics(region).get("retained"));
        assertEquals(0.0, at(region, "positive", 240));
        assertTrue(Double.isNaN(at(region, "positive", 234)));
    }

    @Test void emptyLibraryWarnsAndPairedInputFailsAtomically() throws Exception {
        var file = bam(new Alignment("chr1", 12, 0x400, 60, "5M", "dup"));
        Path empty = run(file, "empty", "bamscale", 0);
        assertEquals("NA", metrics(empty).get("rpm_factor"));
        assertTrue(Files.isRegularFile(empty.resolve("positive.bw")));
        assertTrue(Files.readString(empty.resolve("WARNINGS.md")).contains("Zero reads"));
        file = bam(new Alignment("chr1", 12, 1 | 64 | 8, 60, "5M", "mate"));
        Path rejected = run(file, "paired", "author", 2);
        assertFalse(Files.exists(rejected.resolve("positive.bw")));
        assertTrue(Files.readString(rejected.resolve("WARNINGS.md")).contains("single-end"));
    }
}
