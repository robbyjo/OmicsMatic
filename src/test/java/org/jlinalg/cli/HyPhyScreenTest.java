/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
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

final class HyPhyScreenTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private static final String HEADER = "code\tdnds\tresults_lt_0_5\tmethods_le_0_5\n";

    private Path source(String text) throws IOException {
        return Files.writeString(dir.resolve("input.tsv"), text);
    }

    @Test void preservesOrderAndPrecisionOnBothSidesOfTheThreshold() throws IOException {
        Path table = source("dnds\tmeta\tcode\textra\r\n"
                + "0.4999584586655862\t1\tNOVZ\t\r\n"
                + "0.5000\t2\tNOVA\t\r\n"
                + "0.5000000000000000000001\t3\tNOVB\t\r\n"
                + "4.999499999999999999999e-1\t4\tNOVC\t\r\n"
                + "0.49995\t5\tNOVD\t\r\n"
                + "0.0000\t6\tNOVE\t\r\n"
                + "1e-1000000\t7\tNOVF\t");
        Map<String,Long> counts = HyPhyScreen.run(table, dir, warnings);
        assertEquals(List.of("output_rows", "below", "equal", "above", "zero", "rounding_changes"),
                List.copyOf(counts.keySet()));
        assertEquals(List.of(7L, 5L, 1L, 1L, 1L, 2L), List.copyOf(counts.values()));
        assertEquals(HEADER
                + "NOVZ\t0.4999584586655862\tyes\tyes\n"
                + "NOVA\t0.5000\tno\tyes\n"
                + "NOVB\t0.5000000000000000000001\tno\tno\n"
                + "NOVC\t4.999499999999999999999e-1\tyes\tyes\n"
                + "NOVD\t0.49995\tyes\tyes\n"
                + "NOVE\t0.0000\tyes\tyes\n"
                + "NOVF\t1e-1000000\tyes\tyes\n", Files.readString(dir.resolve("families.tsv")));
        assertEquals(3, warnings.size());
        assertTrue(warnings.get(0).contains("retained families only"));
        assertTrue(warnings.get(1).contains("exactly 0.5"));
        assertTrue(warnings.get(2).contains("four decimals"));
    }

    @Test void gzipIsRecognizedByContentAndUtf8IdsRemainDistinct() throws IOException {
        Path file = dir.resolve("compressed.dat");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write("\uFEFFcode\tdnds\nα1\t.400\nα2\t5.01E-1\n".getBytes(StandardCharsets.UTF_8));
        }
        var counts = HyPhyScreen.run(file, dir, warnings);
        assertEquals(List.of(2L, 1L, 0L, 1L, 0L, 0L), List.copyOf(counts.values()));
        assertEquals(HEADER + "α1\t.400\tyes\tyes\nα2\t5.01E-1\tno\tno\n",
                Files.readString(dir.resolve("families.tsv")));
        assertEquals(1, warnings.size());
    }

    @Test void flagsUseExactNumericComparisonRegardlessOfScale() {
        assertEquals("yes\tyes", HyPhyScreen.flags(new BigDecimal("0.49999999999999999999")));
        assertEquals("no\tyes", HyPhyScreen.flags(new BigDecimal("50e-2")));
        assertEquals("no\tno", HyPhyScreen.flags(new BigDecimal("0.50000000000000000001")));
        assertThrows(IllegalArgumentException.class, () -> HyPhyScreen.flags(new BigDecimal("-0.01")));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "", "code\tdnds\n", "code\tvalue\nA\t0\n", "id\tdnds\nA\t0\n", "code\tdnds\tdnds\nA\t0\t1\n",
            "code\tdnds\t\nA\t1\t0\n", "code\tdnds\nA\t0\nA\t0\n", "code\tdnds\nA\t0\n\nB\t0\n",
            "code\tdnds\n\t1\n", "code\tdnds\n   \t0\n", "code\tdnds\n A\t0\n", "code\tdnds\nA \t0\n",
            "code\tdnds\nA\t\n", "code\tdnds\nA\t0\nB\n", "code\tdnds\nA\t1\t\n",
            "code\tdnds\nA\t-0.0000000001\n", "code\tdnds\nA\tNaN\n", "code\tdnds\nA\tInfinity\n",
            "code\tdnds\nA\t.5x\n", "code\tdnds\nA\t 0.1\n", "code\tdnds\nA\t1E\n"
    })
    void rejectsInvalidTablesWithoutPartialOutputs(String text) throws IOException {
        Path input = source(text);
        assertThrows(IOException.class, () -> HyPhyScreen.run(input, dir, warnings));
        try (var paths = Files.list(dir)) {
            assertEquals(List.of(input), paths.toList());
        }
    }

    @Test void invalidUtf8FailsInsteadOfReplacingFamilyIdentifiers() throws IOException {
        Path input = source("code\tdnds\nA\t0.1\n");
        Files.write(input, new byte[] {(byte) 0xff, '\t', '1', '\n'}, java.nio.file.StandardOpenOption.APPEND);
        assertThrows(IOException.class, () -> HyPhyScreen.run(input, dir, warnings));
        assertFalse(Files.exists(dir.resolve("families.tsv")));
    }

    @Test void neverOverwritesAnExistingResult() throws IOException {
        Path original = Files.writeString(dir.resolve("families.tsv"), "keep\n");
        Path input = source("code\tdnds\nA\t1.0\n");
        assertThrows(IOException.class, () -> HyPhyScreen.run(input, dir, warnings));
        assertEquals("keep\n", Files.readString(original));
    }
}
