/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SmRegionsReferenceTest {
    @TempDir Path dir;

    @Test void closedIntervalsAndMixedCaseWithoutSidecars() throws IOException {
        Path fasta = dir.resolve("tiny.fa");
        String text = ">chr1 description with spaces\r\nacgt\r\nNGac\r\nt\r\n>scaffold\tseparate\r\ncga";
        Files.writeString(fasta, text);
        try (var ref = new SmRegionsReference(fasta)) {
            assertEquals("ACGTNGACT", ref.bases("chr1", 1, 9));
            assertEquals("TNGAC", ref.bases("chr1", 4, 8));
            assertEquals("T", ref.bases("chr1", 9, 9));
            assertEquals("CGA", ref.bases("scaffold", 1, 3));
            assertEquals("ACG", ref.bases("1", 1, 3));
            assertEquals("A", ref.bases("chr1", 1, 1));
            for (String id : List.of("", "CHR1", "chr1 ", "chr2", "chr1 description"))
                assertThrows(IOException.class, () -> ref.bases(id, 1, 1));
            assertThrows(IOException.class, () -> ref.bases(null, 1, 1));
        }
        assertEquals(text, Files.readString(fasta));
        try (var entries = Files.list(dir)) { assertEquals(List.of(fasta), entries.toList()); }
    }

    @Test void onlyCanonicalHumanNamesAcceptAnOptionalChrPrefix() throws IOException {
        var records = new StringBuilder();
        for (int i = 1; i <= 22; i++) records.append(">chr").append(i).append("\nG\n");
        records.append(">X\nC\n>chrY\nA\n>chrM\nT\n>chr23\nC\n>MT\nG\n>chrUn\nT\n>Un\nA\n");
        Path fasta = Files.writeString(dir.resolve("aliases.fa"), records);
        try (var ref = new SmRegionsReference(fasta)) {
            for (int i = 1; i <= 22; i++) assertEquals("G", ref.bases(Integer.toString(i), 1, 1));
            assertEquals("C", ref.bases("chrX", 1, 1));
            assertEquals("A", ref.bases("Y", 1, 1));
            assertEquals("T", ref.bases("M", 1, 1));
            assertEquals("G", ref.bases("MT", 1, 1));
            assertEquals("C", ref.bases("chr23", 1, 1));
            assertEquals("T", ref.bases("chrUn", 1, 1));
            assertEquals("A", ref.bases("Un", 1, 1));
            for (String id : List.of("23", "chrMT", "01", "x", "Chr1", "chrchr1"))
                assertThrows(IOException.class, () -> ref.bases(id, 1, 1));
        }
    }

    @Test void ambiguousCanonicalNamesFailEvenOnAnExactMatch() throws IOException {
        Path fasta = Files.writeString(dir.resolve("both.fa"), ">1\nT\n>chr1\nA\n>chrM\nG\n>M\nG\n>2\nC\n");
        try (var ref = new SmRegionsReference(fasta)) {
            for (String id : List.of("1", "chr1", "M", "chrM"))
                assertThrows(IOException.class, () -> ref.bases(id, 1, 1));
            assertEquals("C", ref.bases("2", 1, 1));
        }
    }

    @Test void boundsCannotCrossContigsOrWrap() throws IOException {
        Path fasta = Files.writeString(dir.resolve("bounds.fa"), ">chr1\nACG\n>chr2\nTTT\n");
        try (var ref = new SmRegionsReference(fasta)) {
            for (int[] p : new int[][]{{0, 1}, {-1, 1}, {2, 1}, {3, 4}, {4, 4},
                    {1, Integer.MAX_VALUE}, {Integer.MIN_VALUE, Integer.MAX_VALUE}})
                assertThrows(IOException.class, () -> ref.bases("chr1", p[0], p[1]));
        }
    }

    @Test void checkBasesOnlyAtRequestedSites() throws IOException {
        Path fasta = Files.writeString(dir.resolve("ambiguous.fa"), ">chrM\nanRytg\n");
        try (var ref = new SmRegionsReference(fasta)) {
            assertEquals("AN", ref.bases("chrM", 1, 2));
            assertEquals("TG", ref.bases("chrM", 5, 6));
            assertThrows(IOException.class, () -> ref.bases("chrM", 2, 3));
            assertThrows(IOException.class, () -> ref.bases("chrM", 4, 4));
        }
    }

    @Test void rejectMalformedRecordsBeforeCoordinateLookup() throws IOException {
        for (String text : List.of("", "AA\n", ">\nT\n", ">x\n>x2\nAA\n", ">x\nA\n>x second\nG\n",
                ">x\nAA\nA\nTT\n", ">x\nA CGT\n", ">x\nA\tCGT\n", ">x\nAC>GT\n")) {
            Path fasta = Files.writeString(dir.resolve("malformed.fa"), text);
            assertThrows(IOException.class, () -> new SmRegionsReference(fasta).close(), text);
        }
    }

    @Test void verifyExistingIndexAndRejectStaleOffset() throws IOException {
        Path fasta = Files.writeString(dir.resolve("checked.fa"), ">c\nacg\ntt\n");
        Path fai = Files.writeString(dir.resolve("checked.fa.fai"), "c\t5\t3\t3\t4\n");
        try (var ref = new SmRegionsReference(fasta)) {
            assertEquals("CGTT", ref.bases("c", 2, 5));
        }
        Files.writeString(fai, "c\t5\t4\t3\t4\n");
        assertThrows(IOException.class, () -> new SmRegionsReference(fasta).close());
        assertEquals("c\t5\t4\t3\t4\n", Files.readString(fai));
    }

    @Test void readAcrossBlocksAndFailAfterTruncation() throws IOException {
        String line = "acgtn".repeat(13);
        String data = (line + "\n").repeat(1100) + "t";
        Path fasta = Files.writeString(dir.resolve("long.fa"), ">c\n" + data);
        try (var ref = new SmRegionsReference(fasta)) {
            String expected = "ACGTN".repeat(13 * 1100) + "T";
            assertEquals(expected.substring(2), ref.bases("c", 3, expected.length()));
            Files.writeString(fasta, ">c\nAC\n");
            assertThrows(IOException.class, () -> ref.bases("c", 1, 5));
        }
    }
}
