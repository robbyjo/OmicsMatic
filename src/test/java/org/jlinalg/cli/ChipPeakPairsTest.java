/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class ChipPeakPairsTest {
    @TempDir Path dir;

    private Path text(String name, String content) throws IOException {
        return Files.writeString(dir.resolve(name), content);
    }

    private Path gzip(String name, String content) throws IOException {
        Path file = dir.resolve(name);
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(content.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private static String peak(String chrom, long summit) {
        // Deliberately off-centre. Negative strand does not reverse the reference-coordinate shift.
        return chrom + "\t" + (summit - 7) + "\t" + (summit + 40) + "\t.\t0\t-\t1\t-1\t-1\t7\n";
    }

    @Test void sharesIdsAndOrderAcrossBedFilesAndAuditsEveryPeak() throws Exception {
        Path sizes = gzip("sizes.gz", "chr1 5000\nchr2 5000\n");
        Path mask = gzip("mask.bed.gz", "chr1\t3000\t3001\tmasked\nchr1\t0\t1\n");
        Path peaks = gzip("peaks", "track name=peaks\n# excluded headers\n\n" +
                peak("chr2", 4900) + peak("chr1", 1099) + peak("chr1", 3000) +
                peak("chr1", 4000) + peak("chr2", 1100) + peak("chr2", 4901) +
                peak("chr2", 1100) + peak("chrUn", 2000));
        Path out = Files.createDirectory(dir.resolve("out"));
        assertEquals(3, ChipPeakPairs.select(peaks, sizes, mask, out));
        assertEquals("chr2\t4800\t5000\tp1\nchr2\t1000\t1200\tp5\nchr2\t1000\t1200\tp7\n",
                Files.readString(out.resolve("foreground.bed")));
        assertEquals("chr2\t3800\t4000\tp1\nchr2\t0\t200\tp5\nchr2\t0\t200\tp7\n",
                Files.readString(out.resolve("background.bed")));
        assertEquals("pair_id\tchrom\tsummit\tstatus\n" +
                "p1\tchr2\t4900\tRETAINED\np2\tchr1\t1099\tBOUNDS\np3\tchr1\t3000\tBLACKLIST\n" +
                "p4\tchr1\t4000\tBLACKLIST\np5\tchr2\t1100\tRETAINED\np6\tchr2\t4901\tBOUNDS\n" +
                "p7\tchr2\t1100\tRETAINED\np8\tchrUn\t2000\tBOUNDS\n",
                Files.readString(out.resolve("pairs.tsv")));
        assertEquals("input_peaks\tbounds_exclusions\tblacklist_pair_exclusions\tretained_pairs\n8\t3\t2\t3\n",
                Files.readString(out.resolve("counts.tsv")));
    }

    @Test void halfOpenMaskAllowsTouchingEdgesAndFindsNestedOverlaps() throws Exception {
        Path sizes = text("sizes", "chr1 20000\n");
        Path mask = text("mask", "browser position chr1:1-10000\nchr1 2100 2200\nchr1 1800 1900\n" +
                "chr1 1100 1150\nchr1 800 900\nchr1 4800 4801\nchr1 4700 4901\nchr1 4700 4710\n" +
                "chr1 9099 9100\nchr1 8000 8010\n");
        Path peaks = text("peaks", peak("chr1", 2000) + peak("chr1", 5000) + peak("chr1", 9000));
        Path out = Files.createDirectory(dir.resolve("out"));
        assertEquals(1, ChipPeakPairs.select(peaks, sizes, mask, out));
        assertEquals("chr1\t1900\t2100\tp1\n", Files.readString(out.resolve("foreground.bed")));
        assertTrue(Files.readString(out.resolve("counts.tsv")).endsWith("3\t0\t2\t1\n"));
    }

    @Test void zeroPairsStillReportsExclusionsAndNeverWrapsAtLongLimit() throws Exception {
        Path sizes = text("sizes", "chr1 " + Long.MAX_VALUE + "\n");
        Path peaks = text("peaks", peak("chr1", Long.MAX_VALUE - 50) + peak("chr1", 100));
        Path out = Files.createDirectory(dir.resolve("out"));
        assertEquals(0, ChipPeakPairs.select(peaks, sizes, text("mask", ""), out));
        assertEquals(0, Files.size(out.resolve("foreground.bed")));
        assertEquals(0, Files.size(out.resolve("background.bed")));
        assertTrue(Files.readString(out.resolve("counts.tsv")).endsWith("2\t2\t0\t0\n"));
    }

    @Test void badSummitsAndMalformedRowsDoNotLeavePartialBeds() throws Exception {
        Path sizes = text("sizes", "chr1 10000\n");
        Path mask = text("mask", "");
        Path out = Files.createDirectory(dir.resolve("out"));
        String prefix = "chr1 1200 1250 name 0 . 1 -1 -1";
        for (String row : List.of(prefix, prefix + " -1", prefix + " 50", prefix + " 4.5", prefix + " 20 extra",
                "chr1 -1 20 name 0 . 1 -1 -1 1", "chr1 20 20 name 0 . 1 -1 -1 0")) {
            Path peaks = text("peaks", "# comment\n" + peak("chr1", 1500) + row + "\n");
            IOException error = assertThrows(IOException.class, () -> ChipPeakPairs.select(peaks, sizes, mask, out));
            assertTrue(error.getMessage().contains("peaks:3:"), error.getMessage());
            try (var files = Files.list(out)) { assertEquals(0, files.count()); }
        }
        assertThrows(IOException.class, () -> ChipPeakPairs.select(text("empty", "# only\n"), sizes, mask, out));
    }

    @Test void rejectsInvalidReferenceDataAndNeverClobbersExistingOutputs() throws Exception {
        Path peaks = text("peaks", peak("chr1", 3000));
        Path mask = text("mask", "");
        Path out = Files.createDirectory(dir.resolve("out"));
        for (String sizes : List.of("", "chr1 0", "chr1 -2", "chr1 10000\nchr1 10000", "chr1 size")) {
            assertThrows(IOException.class, () -> ChipPeakPairs.select(peaks, text("sizes", sizes), mask, out));
        }
        Path sizes = text("sizes", "chr1 10000");
        for (String bed : List.of("chr1 1", "chr1 -1 1", "chr1 4 4", "chr1 1 10001", "unknown 1 2")) {
            assertThrows(IOException.class, () -> ChipPeakPairs.select(peaks, sizes, text("bad", bed), out));
        }
        Path existing = Files.writeString(out.resolve("pairs.tsv"), "keep\n");
        assertThrows(FileAlreadyExistsException.class, () -> ChipPeakPairs.select(peaks, sizes, mask, out));
        assertEquals("keep\n", Files.readString(existing));
        assertFalse(Files.exists(out.resolve("foreground.bed")));
        assertFalse(Files.exists(out.resolve("background.bed")));
        assertFalse(Files.exists(out.resolve("counts.tsv")));
    }
}
