/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class SeqinrSupportTest {
    private static final String HEADER = "cohort\tgene\ttranscript\tjunction\treads\n";
    private static final String REPORT = "cohort\tgene\ttranscript\tn\tmedian\tcovered\tfraction\tsupported\tstrict_supported\n";
    private static final String ONE = "A\tG\tT\t1\t8\n";
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private Path input(String text) throws IOException {
        return Files.writeString(dir.resolve("input.tsv"), text);
    }

    private Path report() { return dir.resolve("support.tsv"); }

    @Test void independentCohortsAndFirstOccurrenceOrderWithShuffledJunctions() throws IOException {
        var input = input(HEADER
                + "B\tG\tT\t3\t8\n"
                + "A\tG\tT\t1\t7\n"
                + "B\tG\tT\t1\t7\n"
                + "B\tG\tU\t1\t8\n"
                + "B\tG\tT\t4\t15\n"
                + "A\tG\tT\t2\t0\n"
                + "B\tG\tT\t2\t9");
        assertEquals(Map.of("groups", 3L, "junctions", 7L, "supported", 2L, "strict_supported", 1L,
                "boundary", 1L, "zero_reads", 1L), SeqinrSupport.summarize(input, dir, warnings));
        assertEquals(REPORT
                + "B\tG\tT\t4\t8.5\t3\t0.75\tYes\tNo\n"
                + "A\tG\tT\t2\t3.5\t0\t0.0\tNo\tNo\n"
                + "B\tG\tU\t1\t8\t1\t1.0\tYes\tYes\n", Files.readString(report()));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("75%") && w.contains("boundary")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("trailing")));
    }

    @Test void gzipCrLfUtf8AndIntegerLimitMedians() throws IOException {
        Path input = dir.resolve("counts");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(input))) {
            gzip.write((HEADER + "A\tβ\tT\t1\t2147483647\n"
                    + "A\tβ\tT\t2\t2147483646\n"
                    + "A\tβ\tU\t1\t2147483647\n")
                    .replace("\n", "\r\n").getBytes(StandardCharsets.UTF_8));
        }
        SeqinrSupport.summarize(input, dir, warnings);
        assertEquals(REPORT + "A\tβ\tT\t2\t2147483646.5\t2\t1.0\tYes\tYes\n"
                + "A\tβ\tU\t1\t2147483647\t1\t1.0\tYes\tYes\n", Files.readString(report()));
        assertFalse(warnings.stream().anyMatch(w -> w.contains("boundary")));
    }

    @Test void headerOnlyProducesEmptyTableAndZeroCounters() throws IOException {
        assertEquals(Map.of("groups", 0L, "junctions", 0L, "supported", 0L, "strict_supported", 0L,
                "boundary", 0L, "zero_reads", 0L), SeqinrSupport.summarize(input(HEADER), dir, warnings));
        assertEquals(REPORT, Files.readString(report()));
    }

    private void reject(String text) throws IOException {
        Path file = input(text);
        assertThrows(IOException.class, () -> SeqinrSupport.summarize(file, dir, warnings));
        assertFalse(Files.exists(report()));
    }

    @Test void rejectsDuplicatesGapsAndChangingGene() throws IOException {
        reject(HEADER + ONE + ONE);
        reject(HEADER + ONE + "A\tG\tT\t01\t9\n");
        reject(HEADER + "A\tG\tT\t2\t8\n");
        reject(HEADER + ONE + "A\tG\tT\t3\t8\n");
        reject(HEADER + ONE + "A\tH\tT\t2\t8\n");
        reject(HEADER + "A\tG\tT\t2147483647\t8\n");
    }

    @Test void rejectsMalformedAndOversizeRows() throws IOException {
        reject("");
        reject(HEADER.replace("reads", "Reads") + ONE);
        reject(HEADER + ONE + "\n");
        reject(HEADER + "A\tG\tT\t1\n");
        reject(HEADER + "A\tG\tT\t1\t2\tother\n");
        reject(HEADER + "\tG\tT\t1\t2\n");
        reject(HEADER + "A\t \tT\t1\t2\n");
        reject(HEADER + "A\tG\tNA\t1\t2\n");
        reject(HEADER + "A".repeat(65_536) + "\tG\tT\t1\t2\n");
        reject(HEADER + "A\tG\tT\t0\t8\n");
        for (String invalid : List.of("", " ", "-1", "1.0", "1e3", "NA", "+1", "2147483648", "１２")) {
            reject(HEADER + "A\tG\tT\t" + invalid + "\t8\n");
            reject(HEADER + "A\tG\tT\t1\t" + invalid + "\n");
        }
    }

    @Test void rejectsInvalidUtf8AndCorruptGzipBeforeWriting() throws IOException {
        Path file = input(HEADER + ONE);
        byte[] data = Files.readAllBytes(file);
        data[HEADER.length()] = (byte) 0xff;
        Files.write(file, data);
        assertThrows(IOException.class, () -> SeqinrSupport.summarize(file, dir, warnings));
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write((HEADER + ONE).getBytes(StandardCharsets.UTF_8));
        }
        data = Files.readAllBytes(file);
        data[data.length - 8] ^= 1;
        Files.write(file, data);
        assertThrows(IOException.class, () -> SeqinrSupport.summarize(file, dir, warnings));
        assertFalse(Files.exists(report()));
    }

    @Test void preservesExistingOutput() throws IOException {
        Path file = input(HEADER + ONE);
        Files.writeString(report(), "retain");
        assertThrows(IOException.class, () -> SeqinrSupport.summarize(file, dir, warnings));
        assertEquals("retain", Files.readString(report()));
    }
}
