/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class LdscBatchTablesTest {
    @TempDir Path dir;
    private static final String HEADER = "CHR\tSNP\tBP\tL2\tW_L2\n";
    private static final String PANEL = HEADER + "1\tr1\t10\t-2\t0\n1\tr2\t10\t2\t1\n22\tr3\t1\t3\t.5\n";
    private static final String TRAIT = "SNP\tA1\tA2\tZ\tN\n";

    private Path write(String data) throws IOException {
        return Files.writeString(dir.resolve("table.tsv"), data);
    }

    @Test void alignsUnsortedGzipTraitAndCountsOffPanelRows() throws IOException {
        var ref = LdscBatchTables.reference(write(PANEL));
        assertArrayEquals(new String[]{"r1", "r2", "r3"}, ref.snps());
        assertArrayEquals(new double[]{-2, 2, 3}, ref.ld());
        assertArrayEquals(new double[]{0, 1, .5}, ref.weights());
        assertArrayEquals(new byte[3], ref.alleles());
        assertEquals(Map.of("r1", 0, "r2", 1, "r3", 2), ref.index());
        Path input = dir.resolve("trait.tsv.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(input))) {
            gzip.write(("\ufeffA2\tZ\tSNP\textra\tA1\tN\nA\t-1.2e1\tr3\tx\tT\t100.5\n"
                    + "C\t0\tother\tx\tG\t50\nG\t+.75\tr1\tx\tC\t200\n").getBytes(StandardCharsets.UTF_8));
        }
        var trait = LdscBatchTables.trait(input, ref);
        assertArrayEquals(new double[]{.75, 0, -12}, trait.z());
        assertArrayEquals(new double[]{200, 0, 100.5}, trait.n());
        assertArrayEquals(new byte[]{7, 0, 13}, trait.alleles());
        assertEquals(1, trait.outside());
    }

    @Test void distinguishesInvalidAllelesFromAbsenceWithoutChangingSigns() throws IOException {
        var ref = LdscBatchTables.reference(write("A2\tW_L2\tBP\tSNP\tCHR\tL2\tA1\textra\n"
                + "C\t1\t1\tr1\t1\t2\tA\tx\nA\t1\t2\tr2\t1\t3\tA\ty\nT\t1\t3\tr3\t1\t4\tAG\tz\n"));
        assertArrayEquals(new byte[]{2, -1, -1}, ref.alleles());
        var trait = LdscBatchTables.trait(write(TRAIT + "r2\ta\tC\t-2\t1\nr1\tC\tA\t-4\t10\n"), ref);
        assertArrayEquals(new byte[]{5, -1, 0}, trait.alleles());
        assertArrayEquals(new double[]{-4, -2, 0}, trait.z());
    }

    @Test void retainsRowsBeyondInitialArrayCapacity() throws IOException {
        var panel = new StringBuilder(HEADER);
        for (int i = 1; i <= 1025; i++) panel.append("1\tr").append(i).append("\t").append(i).append("\t2\t1\n");
        var ref = LdscBatchTables.reference(write(panel.toString()));
        assertEquals(1025, ref.snps().length);
        assertEquals("r1025", ref.snps()[1024]);
        assertEquals(1, ref.weights()[1024]);
        assertEquals(2, ref.ld()[1024]);
    }

    @Test void rejectsUnorderedInvalidOrIncompleteReferences() {
        for (String invalid : new String[]{PANEL.replace("1\tr2\t10", "1\tr2\t9"),
                PANEL.replace("1\tr1", "2\tr1"), PANEL.replace("22\tr3", "23\tr3"),
                PANEL.replace("22\tr3", "chr2\tr3"), PANEL.replace("r3\t1", "r3\t0"),
                PANEL.replace("r3", "r1"), PANEL.replace("-2", "1e999"), PANEL.replace(".5", "NaN"),
                HEADER + "1\tr1\t10\t1\t2\n1\tr2\t11\t2\t3\n"})
            assertThrows(IOException.class, () -> LdscBatchTables.reference(write(invalid)), invalid);
    }

    @Test void rejectsBadHeadersAndRaggedOrBlankRows() {
        for (String header : new String[]{"", HEADER.replace("BP", " "), HEADER.replace("SNP", "L2"),
                HEADER.replace("L2\t", "l2\t"), HEADER.replace("\n", "\tA1\n"), HEADER.replace("\n", "\tA2\n")}) {
            var failure = assertThrows(IOException.class, () -> LdscBatchTables.reference(write(header)));
            assertTrue(failure.getMessage().contains(":1:"), failure::getMessage);
        }
        for (String invalid : new String[]{PANEL + "\n", PANEL.replace("r2\t10", "r2"), PANEL.replace("r2\t10", "r2\t10\t1")})
            assertThrows(IOException.class, () -> LdscBatchTables.reference(write(invalid)), invalid);
    }

    @Test void rejectsDuplicateIdsEvenOutsidePanelOrAfterInvalidAlleles() throws IOException {
        var ref = LdscBatchTables.reference(write(PANEL));
        for (String id : new String[]{"r1", "other"}) {
            Path input = write(TRAIT + id + "\tC\tC\t2\t3\n" + id + "\tC\tG\t2\t3\n");
            var failure = assertThrows(IOException.class, () -> LdscBatchTables.trait(input, ref));
            assertTrue(failure.getMessage().contains(":3: Duplicate"));
        }
    }

    @Test void validatesAllRequiredFieldsEvenOutsidePanel() throws IOException {
        var ref = LdscBatchTables.reference(write(PANEL));
        for (String row : new String[]{"", "\tC\tT\t1\t2", "x\t\tT\t1\t2", "x\tG\t.\t1\t2",
                "x\tG\tNA\t1\t2", "x\tG\tC\t1\t", "x\tG\tC\tInfinity\t2", "x\tG\tC\t2\t0",
                "x\tG\tC\t2\t-1", "x\tG\tC\t2\tNaN", "x\tG\tC\t1e900\t1", "x\tG\tC\t1"})
            assertThrows(IOException.class, () -> LdscBatchTables.trait(write(TRAIT + row), ref), row);
    }
}
