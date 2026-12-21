/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieLocoTest {
    @TempDir Path directory;
    private static final List<String> KEYS = List.of("a_b_1", "a_2");

    private Path write(String text) throws IOException {
        return Files.writeString(directory.resolve("sample predictions.loco"), text);
    }

    private void reject(String text) throws IOException {
        Path path = write(text);
        assertThrows(IOException.class, () -> RegenieLoco.read(path, KEYS), text);
    }

    @Test void projectsByKeyAndUsesActualChromosomeNumbers() throws IOException {
        Path path = write("  FID_IID\ta_2 other_3  a_b_1 \r\n"
                + "23  .5  NA -2.5e-3\r\n"
                + "2\t-1.2E+2\t6\t+1.\r\n"
                + "1  0  NA  9");
        var rows = RegenieLoco.read(path, KEYS);
        assertEquals(Set.of(1, 2, 23), rows.keySet());
        assertArrayEquals(new double[]{-0.0025, 0.5}, rows.get(23));
        assertArrayEquals(new double[]{1, -120}, rows.get(2));
        assertArrayEquals(new double[]{9, 0}, rows.get(1));
        assertFalse(rows.containsKey(3));
    }

    @Test void requiresDistinctEligibleKeysAndHeaderTokens() throws IOException {
        Path path = write("FID_IID a_b_1 a_2\n2 1 2\n");
        assertThrows(IOException.class, () -> RegenieLoco.read(path, List.of()));
        assertThrows(IOException.class, () -> RegenieLoco.read(path, List.of("a_2", "a_2")));
        assertThrows(IOException.class, () -> RegenieLoco.read(path, List.of("")));
        reject("FID_IID a_b_1 other_2\n1 0 1\n");
        reject("FID_IID a_b_1 a_2 a_b_1\n1 0 1 2\n");
        reject("FID_IID extra a_b_1 a_2 extra\n1 NA 0 1 NA\n");
    }

    @Test void rejectsMalformedHeadersAndWidths() throws IOException {
        for (String text : List.of("", "\n", "FID_IID\n", "IID a_b_1 a_2\n1 1 2\n",
                "FID_IID a_b_1 a_2\n", "FID_IID a_b_1 a_2\n\n",
                "FID_IID a_b_1 a_2\n1 1\n", "FID_IID a_b_1 a_2\n1 1 2 3\n",
                "FID_IID a_b_1 a_2 extra\n1 1 2 3\n2 1 2\n")) reject(text);
    }

    @Test void rejectsInvalidAndRepeatedChromosomes() throws IOException {
        for (String chromosome : List.of("0", "-1", "24", "X", "chr1", "1.0", "999999999999"))
            reject("FID_IID a_b_1 a_2\n" + chromosome + " 0 1\n");
        reject("FID_IID a_b_1 a_2\n2 1 2\n23 3 4\n2 5 6\n");
    }

    @Test void onlyUnselectedPredictionsCanBeNA() throws IOException {
        reject("FID_IID extra a_b_1 a_2\n1 0 NA 3\n");
        for (String invalid : List.of("nan", "NaN", "Infinity", "-Infinity", "1e999", "1.2x", "1f", "0x1p0")) {
            reject("FID_IID a_b_1 a_2\n1 0 " + invalid + "\n");
            reject("FID_IID a_b_1 a_2 extra\n1 0 1 " + invalid + "\n");
        }
    }

    @Test void wideRowsAllowSparseSelectionAcrossReaderBuffers() throws IOException {
        StringBuilder header = new StringBuilder("FID_IID");
        StringBuilder row = new StringBuilder("19");
        for (int i = 0; i < 20000; i++) {
            header.append(" F_").append(i);
            row.append(' ').append(i);
        }
        var result = RegenieLoco.read(write(header + "\n" + row), List.of("F_19999", "F_0", "F_8421"));
        assertArrayEquals(new double[]{19999, 0, 8421}, result.get(19));
    }
}
