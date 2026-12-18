/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CovermCliTest {
    @TempDir Path dir;

    private static SAMFileHeader header(String name, int length) {
        var header = new SAMFileHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new SAMSequenceRecord(name, length));
        return header;
    }

    private static SAMRecord read(SAMFileHeader header, String name, String ref, int start,
                                  String cigar, int flags) {
        var r = new SAMRecord(header);
        r.setReadName(name);
        r.setFlags(flags);
        r.setReferenceName(ref);
        r.setAlignmentStart(start);
        r.setMappingQuality(60);
        r.setCigarString(cigar);
        int length = r.getCigar().getReadLength();
        r.setReadString("A".repeat(length));
        r.setBaseQualityString("I".repeat(length));
        r.setAttribute("NM", 0);
        return r;
    }

    private Path bam(String name, SAMFileHeader header, SAMRecord... reads) {
        Path path = dir.resolve(name);
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header, true, path.toFile())) {
            for (var read : reads) writer.addAlignment(read);
        }
        return path;
    }

    private String launch(int expected, String destination, String... args) {
        Path out = dir.resolve(destination);
        var command = new ArrayList<>(List.of("coverm", "genome"));
        command.addAll(List.of(args));
        command.addAll(List.of("--out", out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var p = new PrintStream(bytes, true, UTF_8)) {
            int code = JLinAlgCli.run(command.toArray(String[]::new), p, p);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        String message = bytes.toString(UTF_8);
        if (expected != 0) {
            assertTrue(message.contains(expected == 3 ? "WARNING" : "ERROR"), message);
            assertFalse(Files.exists(out), "A skipped or failed analysis must not publish a directory");
        }
        return message;
    }

    private void singleMean(String destination, String sample, float expected) throws IOException {
        var rows = Files.readAllLines(dir.resolve(destination).resolve("coverage.tsv"));
        assertEquals(2, rows.size());
        assertEquals("Genome\t" + sample + " Mean", rows.get(0));
        var fields = rows.get(1).split("\t", -1);
        assertEquals(2, fields.length);
        assertEquals("genome1", fields[0]);
        assertEquals(expected, Float.parseFloat(fields[1]));
    }

    @Test void bothInteriorBoundariesAndExactlyTenPercentPass() throws IOException {
        var h = header("a", 250);
        Path input = bam("ends.bam", h, read(h, "left", "a", 75, "2M", 0),
                read(h, "middle", "a", 80, "8M", 0), read(h, "right", "a", 175, "2M", 0));
        // Default exclusion retains one-based positions 76 through 175 inclusive.
        launch(0, "ends", "--bam", input.toString(), "--single-genome", "--sample", "S", "-m", "mean");
        singleMean("ends", "S", 0.1f);
        var metrics = Files.readAllLines(dir.resolve("ends/metrics.tsv"));
        assertEquals("sample\tgenome\treferences\tobserved\treads\tdenominator\tcovered\tdepth_sum"
                + "\tcovered_fraction\tmean\tstatus", metrics.get(0));
        assertEquals(2, metrics.size());
        assertTrue(metrics.get(1).startsWith("S\tgenome1\t1\t1\t3\t100\t10\t10\t"), metrics.get(1));
        assertTrue(Files.readString(dir.resolve("ends/manifest.yaml")).contains("input_sha256"));
    }

    @Test void fractionComparisonUsesFloatPrecisionAndOneMeansOnePercent() throws IOException {
        var h = header("a", 153);
        Path input = bam("third.bam", h, read(h, "one", "a", 76, "1M", 0));
        // 0.33333334 is above the exact rational 1/3 but equal to it in binary32.
        for (var threshold : List.of("0.33333334", "0.33333337", "1", "100")) {
            launch(0, threshold, "--bam", input.toString(), "--single-genome", "--min-covered-fraction", threshold);
            singleMean(threshold, "third", threshold.equals("1") || threshold.equals("0.33333334") ? 1f / 3f : 0f);
        }
    }

    @Test void alignedBasesOnlyIncludeMismatchesAndLeaveReferenceGapsUncovered() throws IOException {
        var h = header("a", 11);
        var r = read(h, "gaps", "a", 1, "2S2M1I2M2D1=1X2N1M1H", 0);
        r.setAttribute("NM", 4);
        Path input = bam("split.bam", h, r);
        launch(0, "split", "--bam", input.toString(), "--single-genome", "--contig-end-exclusion", "0");
        singleMean("split", "split", 7f / 11f);
    }

    @Test void overlappingMatesAddDepthButOnlyDistinctPositionsPassTheFractionFilter() throws IOException {
        var h = header("a", 250);
        var first = read(h, "pair", "a", 76, "6M", 99);
        var second = read(h, "pair", "a", 78, "6M", 147);
        first.setMateReferenceName("a");
        first.setMateAlignmentStart(78);
        first.setInferredInsertSize(8);
        second.setMateReferenceName("a");
        second.setMateAlignmentStart(76);
        second.setInferredInsertSize(-8);
        var unmapped = new SAMRecord(h);
        unmapped.setReadName("unplaced");
        unmapped.setReadUnmappedFlag(true);
        unmapped.setReadString("A");
        unmapped.setBaseQualityString("I");
        Path input = bam("flags.bam", h, first, second, read(h, "duplicate", "a", 90, "1M", 1024),
                read(h, "qc", "a", 100, "1M", 512), read(h, "second", "a", 110, "20M", 256),
                read(h, "supp", "a", 130, "20M", 2048), unmapped);
        launch(0, "all", "--bam", input.toString(), "--single-genome");
        singleMean("all", "flags", 0.14f);
        launch(0, "paired", "--bam", input.toString(), "--single-genome", "--proper-pairs-only");
        singleMean("paired", "flags", 0f);
        var metrics = Files.readAllLines(dir.resolve("paired/metrics.tsv")).get(1);
        assertTrue(metrics.startsWith("flags\tgenome1\t1\t1\t2\t100\t8\t12\t"), metrics);
        assertTrue(metrics.endsWith("\tbelow_minimum"), metrics);
        launch(0, "eight", "--bam", input.toString(), "--single-genome", "--proper-pairs-only",
                "--min-covered-fraction", "8");
        singleMean("eight", "flags", 0.12f);
    }

    @Test void shortContigsDependOnObservationAndMissingDefinitionsWarn() throws IOException {
        var h = header("long", 250);
        h.addSequence(new SAMSequenceRecord("short_seen", 100));
        h.addSequence(new SAMSequenceRecord("short_unseen", 100));
        h.addSequence(new SAMSequenceRecord("exact", 150));
        Path input = bam("pool.bam", h, read(h, "a", "long", 76, "50M", 0),
                read(h, "b", "short_seen", 1, "50M", 0));
        Path map = Files.writeString(dir.resolve("map.tsv"), "g\tlong\ng\tshort_seen\ng\tshort_unseen\n"
                + "g\texact\ng\toutside\n");
        String log = launch(0, "pool", "--bam", input.toString(), "--genome-definition", map.toString());
        assertTrue(log.contains("WARNING") && log.contains("missing from BAM header"), log);
        // The unobserved short contig contributes its entire length, the observed short one contributes zero.
        var rows = Files.readAllLines(dir.resolve("pool/coverage.tsv"));
        assertEquals(2, rows.size());
        assertEquals("Genome\tpool Mean", rows.get(0));
        assertEquals("g", rows.get(1).split("\t")[0]);
        assertEquals(0.25f, Float.parseFloat(rows.get(1).split("\t")[1]));
    }

    @Test void samplePathsAreRelativeToTableAndSeparatorGroupsContigs() throws IOException {
        Files.createDirectory(dir.resolve("inputs"));
        var h = header("A_one", 250);
        h.addSequence(new SAMSequenceRecord("A_two", 250));
        h.addSequence(new SAMSequenceRecord("B_three", 250));
        bam("inputs/f.bam", h, read(h, "first", "A_one", 76, "60M", 0));
        bam("inputs/s.bam", h, read(h, "second", "B_three", 76, "40M", 0));
        Path samples = Files.writeString(dir.resolve("inputs/samples.tsv"), "sample\tbam\nZ\tf.bam\nA\ts.bam\n");
        launch(0, "matrix", "--samples", samples.toString(), "--separator", "_");
        var rows = Files.readAllLines(dir.resolve("matrix/coverage.tsv"));
        assertEquals("Genome\tZ Mean\tA Mean", rows.get(0));
        assertEquals(3, rows.size());
        var a = rows.get(1).split("\t");
        var b = rows.get(2).split("\t");
        assertEquals("A", a[0]);
        assertEquals("B", b[0]);
        assertEquals(0.3f, Float.parseFloat(a[1]));
        assertEquals(0f, Float.parseFloat(a[2]));
        assertEquals(0f, Float.parseFloat(b[1]));
        assertEquals(0.4f, Float.parseFloat(b[2]));
        assertEquals(5, Files.readAllLines(dir.resolve("matrix/metrics.tsv")).size());
    }

    @Test void badArgumentsAndMalformedInputsFailBeforePublication() throws IOException {
        var h = header("a", 250);
        var r = read(h, "mapped", "a", 76, "50M", 0);
        Path input = bam("ok.bam", h, r);
        launch(2, "ambiguous", "--bam", input.toString(), "--single-genome", "--separator", "_");
        launch(2, "percent", "--bam", input.toString(), "--single-genome", "--min-covered-fraction", "101");
        Path map = Files.writeString(dir.resolve("map.tsv"), "g\tmissing\n");
        launch(2, "absent", "--bam", input.toString(), "--genome-definition", map.toString());
        Path malformed = Files.writeString(dir.resolve("bad.bam"), "plain text\n");
        launch(2, "invalid", "--bam", malformed.toString(), "--single-genome");
        r.setAttribute("NM", null);
        launch(2, "no-nm", "--bam", bam("no-nm.bam", h, r).toString(), "--single-genome");
        Path duplicate = Files.writeString(dir.resolve("samples.tsv"), "sample\tbam\nX\tok.bam\nX\tok.bam\n");
        launch(2, "duplicate", "--samples", duplicate.toString(), "--single-genome");
        var unsorted = header("a", 250);
        unsorted.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        Path unordered = bam("unordered.bam", unsorted, read(unsorted, "u", "a", 76, "50M", 0));
        launch(2, "unsorted", "--bam", unordered.toString(), "--single-genome");
    }

    @Test void missingInputsSkipIncludingSecondSampleWithoutPublishingPartialTables() throws IOException {
        launch(3, "missing", "--bam", dir.resolve("missing.bam").toString(), "--single-genome");
        var h = header("a", 250);
        bam("first.bam", h, read(h, "read", "a", 76, "50M", 0));
        Path table = Files.writeString(dir.resolve("samples.tsv"), "sample\tbam\nS1\tfirst.bam\nS2\tmissing.bam\n");
        launch(3, "skip", "--samples", table.toString(), "--single-genome");
    }
}
