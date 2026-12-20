/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class AbiSdsReferencesTest {
    private static final String HEADER = "sample_id\tACTB\tHPRT1";
    private static final String TARGET = HEADER + "\tPLA2G2D";
    private static final String RESULT = "sample_id\tgeometric_mean_cq\n";

    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private boolean run(String input) throws IOException {
        return AbiSdsReferences.summarize(Files.writeString(dir.resolve("input.tsv"), input), dir, warnings);
    }

    private String output(String name) throws IOException {
        return Files.readString(dir.resolve(name));
    }

    private void rejected(String input) {
        assertThrows(IOException.class, () -> run(input));
        assertFalse(Files.exists(dir.resolve("cycles.tsv")));
        assertFalse(Files.exists(dir.resolve("references.tsv")));
    }

    @Test void literalRawMeanAndExactGeNormInput() throws IOException {
        String input = TARGET + "\r\nβ sample\t16.00\t25.0\t3.12e1\r\nA\t+25\t16\t.85";
        assertTrue(run(input));
        assertEquals(TARGET + "\nβ sample\t16.00\t25.0\t3.12e1\nA\t+25\t16\t.85\n", output("cycles.tsv"));
        assertEquals(RESULT + "β sample\t20.0\nA\t20.0\n", output("references.tsv"));
        var m = GeNormAssays.read(dir.resolve("cycles.tsv"), "cq");
        assertEquals(List.of("β sample", "A"), m.samples());
        assertEquals(List.of("ACTB", "HPRT1", "PLA2G2D"), m.genes());
        assertArrayEquals(new double[]{16, 25, 31.2}, m.values()[0], 0.0);
        assertArrayEquals(new double[]{25, 16, .85}, m.values()[1], 0.0);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("RAW Cq")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("efficiencies") && s.contains("calibrators")));
        assertFalse(Files.exists(dir.resolve("normalized.tsv")));
    }

    @Test void missingTargetColumnAndSingleSample() throws IOException {
        String input = HEADER + "\n001\t19.25\t22.50\n";
        assertTrue(run(input));
        assertEquals(input, output("cycles.tsv"));
        assertEquals(RESULT + "001\t" + Math.sqrt(19.25 * 22.5) + "\n", output("references.tsv"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("ONE SAMPLE")));
    }

    @Test void gzipWithoutFilenameSuffix() throws IOException {
        Path file = dir.resolve("values");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write((HEADER + "\na\t22\t22\n").getBytes(StandardCharsets.UTF_8));
        }
        assertTrue(AbiSdsReferences.summarize(file, dir, warnings));
        assertEquals(RESULT + "a\t22.0\n", output("references.tsv"));
    }

    @Test void finiteGeometricMeansSurviveOverflowAndUnderflowOfProduct() throws IOException {
        assertTrue(run(HEADER + "\na\t1e250\t4e250\nb\t1e-250\t4e-250\n"));
        String[] result = output("references.tsv").split("\n");
        assertEquals(2e250, Double.parseDouble(result[1].split("\t")[1]), 1e235);
        assertEquals(2e-250, Double.parseDouble(result[2].split("\t")[1]), 1e-265);
    }

    @Test void headerWithoutSamplesIsNoResult() throws IOException {
        assertFalse(run(TARGET + "\n"));
        assertEquals(TARGET + "\n", output("cycles.tsv"));
        assertEquals(RESULT, output("references.tsv"));
        assertTrue(warnings.stream().anyMatch(s -> s.startsWith("NO_RESULT")));
    }

    @ParameterizedTest @ValueSource(strings = {"", "sample_id,ACTB,HPRT1", "sample_id\tACTB", "id\tACTB\tHPRT1",
            "sample_id\tHPRT1\tACTB", "sample_id\tACTB\tACTB", "sample_id\tACTB\tHPRT", "sample_id\tACTB\tHPRT1\tOTHER"})
    void malformedHeader(String header) {
        rejected(header + "\n");
    }

    @ParameterizedTest @ValueSource(strings = {"", " ", "\"subject\"", "x\001y", "x\ty"})
    void badIdentifier(String id) {
        rejected(HEADER + "\n" + id + "\t25\t22\n");
    }

    @ParameterizedTest @ValueSource(strings = {"", "0", "-0", "-1", "NA", "Undetermined", "NaN", "Infinity",
            "1e400", "1e-500", "0x1.0p2", "12d", "22.4 ", " 22", "22,5", ".e3", "22x"})
    void badCyclePreventsPartialTable(String value) {
        rejected(HEADER + "\na\t15\t23\nb\t" + value + "\t20\n");
    }

    @ParameterizedTest @ValueSource(strings = {"b\t15\t0", "b\t15", "b\t15\t22\t24", "a\t15\t23", "b\t15\t", ""})
    void invalidReferenceRows(String row) {
        rejected(HEADER + "\na\t15\t23\n" + row + "\n");
    }

    @ParameterizedTest @ValueSource(strings = {"x\t18\t20", "x\t18\t20\t", "x\t18\t20\t-1", "x\t18\t20\tNaN"})
    void optionalTargetIsRequiredWhenNamed(String row) {
        rejected(TARGET + "\n" + row + "\n");
    }

    @ParameterizedTest @ValueSource(strings = {"cycles.tsv", "references.tsv"})
    void preservePriorOutputs(String file) throws IOException {
        Files.writeString(dir.resolve(file), "preserved");
        assertThrows(FileAlreadyExistsException.class, () -> run(HEADER + "\ns\t20\t20\n"));
        assertEquals("preserved", output(file));
        assertFalse(Files.exists(dir.resolve(file.equals("cycles.tsv") ? "references.tsv" : "cycles.tsv")));
    }

    @Test void malformedUnicodeCannotRenameASample() throws IOException {
        byte[] bytes = (HEADER + "\nx\t20\t20\n").getBytes(StandardCharsets.UTF_8);
        bytes[HEADER.length() + 1] = (byte) 0xff;
        Path input = Files.write(dir.resolve("bad.tsv"), bytes);
        assertThrows(IOException.class, () -> AbiSdsReferences.summarize(input, dir, warnings));
        assertFalse(Files.exists(dir.resolve("cycles.tsv")));
    }
}
