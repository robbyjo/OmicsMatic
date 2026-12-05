/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BiostringsMotifTest {
    @TempDir Path dir;

    @Test void preservesUnusualDimensionNamesAndLiteralNumericValues() throws IOException {
        String matrix = "base\tp\tp\t\nG\t+0.01\t-0\t3E2\nA\tNA\tNaN\tInf\nA\t-Inf\t6\t7\n";
        Path input = dir.resolve("matrix.tsv.gz"), output = Files.createFile(dir.resolve("out.tsv"));
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(input))) {
            gzip.write(matrix.getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(new BiostringsMotif.Summary(3, 3), BiostringsMotif.reverseComplement(input, output));
        assertEquals("base\tp\tp\t\nG\t7\t6\t-Inf\nA\tInf\tNaN\tNA\nA\t3E2\t-0\t+0.01\n", Files.readString(output));
        Path restored = dir.resolve("restored");
        BiostringsMotif.reverseComplement(output, restored);
        assertEquals(matrix, Files.readString(restored));
    }

    @Test void preservesEmptyDimensions() throws IOException {
        for (String matrix : new String[]{"base\ta\tb\n", "base\nA\nC\n", "base\n"}) {
            Path input = dir.resolve("matrix"), output = dir.resolve("out");
            Files.writeString(input, matrix);
            BiostringsMotif.reverseComplement(input, output);
            assertEquals(matrix, Files.readString(output));
        }
    }

    @Test void rejectsInvalidNumbersAndWidthsBeforeWriting() throws IOException {
        Path input = dir.resolve("matrix"), output = Files.createFile(dir.resolve("out"));
        for (String text : new String[]{"", "base\ta\nG\tfoo\n", "base\ta\nG\t1\t2\n", "base\ta\nG\t\n"}) {
            Files.writeString(input, text);
            assertThrows(IOException.class, () -> BiostringsMotif.reverseComplement(input, output));
            assertEquals(0L, Files.size(output));
        }
        assertThrows(IOException.class, () -> BiostringsMotif.reverseComplement(input, input));
    }
}
