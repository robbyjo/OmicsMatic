/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ForestTableTest {
    @TempDir Path dir;
    private static final String HEADER = "id\tresponse\tx\ty\n";
    private static final String DATA = HEADER + "a\t1\t1\t2\nb\t2\t3\t4\nc\t1\t5\t6\nd\t2\t7\t8\n";
    private static final String PREDICT = "id\ty\tx\ne\t10\t9\n";

    private ForestTable.Data prepare(String training, String prediction, boolean classification) throws IOException {
        Path in = Files.writeString(dir.resolve("input.tsv"), training);
        Path ext = prediction == null ? null : Files.writeString(dir.resolve("other.tsv"), prediction);
        return ForestTable.prepare(in, ext, dir, classification);
    }

    private void reject(String training, String prediction, boolean classification) {
        assertThrows(IOException.class, () -> prepare(training, prediction, classification));
        assertFalse(Files.exists(dir.resolve("train.tsv")));
        assertFalse(Files.exists(dir.resolve("predict.tsv")));
    }

    @Test void mapsOnlyAliasesAndAlignsReorderedFeatures() throws Exception {
        String text = "id\tresponse\tz + 1\tβ (%)\n"
                + "NA\t\"group \"\"B\"\"\"\t1\t2\n"
                + "001\tgroup A\t3\t4\n"
                + "1\tgroup A\t5\t6\n"
                + "a b\t\"group \"\"B\"\"\"\t7\t8\n";
        var data = prepare(text, "id\tβ (%)\tz + 1\n\"test \"\"1\"\"\"\t10\t9\n002\t12\t11\n", true);
        assertEquals(List.of("NA", "001", "1", "a b"), data.ids());
        assertEquals(List.of("group \"B\"", "group A"), data.levels());
        assertEquals(List.of("group \"B\"", "group A", "group A", "group \"B\""), data.responses());
        assertEquals(List.of("z + 1", "β (%)"), data.features());
        assertEquals(List.of("test \"1\"", "002"), data.external());
        for (var list : List.of(data.ids(), data.responses(), data.external(), data.features(), data.levels()))
            assertThrows(UnsupportedOperationException.class, () -> list.add("new"));
        assertEquals("id\tresponse\tX1\tX2\nR1\tC1\t1\t2\nR2\tC2\t3\t4\nR3\tC2\t5\t6\nR4\tC1\t7\t8\n",
                Files.readString(dir.resolve("train.tsv")));
        assertEquals("id\tX1\tX2\nE1\t9\t10\nE2\t11\t12\n", Files.readString(dir.resolve("predict.tsv")));
    }

    @Test void regressionKeepsOriginalNumbersAndNeedsNoExternalSet() throws Exception {
        String input = "id\tresponse\tone\nA\t0\t.1\nB\t+5e-3\t-1\nC\t-0.2500\t0e-400\nD\t7\t3.1\n";
        Path source = dir.resolve("numeric.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(source))) {
            stream.write(input.getBytes(StandardCharsets.UTF_8));
        }
        var data = ForestTable.prepare(source, null, dir, false);
        assertEquals(List.of("0", "+5e-3", "-0.2500", "7"), data.responses());
        assertEquals(List.of("one"), data.features());
        assertTrue(data.external().isEmpty());
        assertTrue(data.levels().isEmpty());
        assertFalse(Files.exists(dir.resolve("predict.tsv")));
        assertEquals("id\tresponse\tX1\nR1\t0\t.1\nR2\t+5e-3\t-1\nR3\t-0.2500\t0e-400\nR4\t7\t3.1\n",
                Files.readString(dir.resolve("train.tsv")));
    }

    @Test void preservesDistinctSpacingWithoutTrimmingKeysOrClasses() throws Exception {
        var data = prepare("id\tresponse\tx\na\tgroup\t1\n a\t group\t2\nb\tgroup\t3\nc\t group\t4\n", null, true);
        assertEquals(List.of("a", " a", "b", "c"), data.ids());
        assertEquals(List.of("group", " group"), data.levels());
    }

    @Test void requiresUniquePredictorsAndExactColumnRoles() {
        for (String header : List.of("id\tresponse", "row\tresponse\tx\ty", "response\tid\tx\ty",
                "id\tx\tresponse\ty", "id\tresponse\tx\tx", "id\tresponse\tx\tid",
                "id\tresponse\tresponse\ty", "id\tresponse\t\ty", "id\tresponse\t \ty",
                "id\tresponse\t\"x\tz\"\ty"))
            reject(DATA.replace(HEADER, header + "\n"), null, false);
        for (String header : List.of("id\tx\tx", "id\tx\tz", "id\tx", "id\tresponse\ty", "x\ty\tid",
                "id\tx\ty\tresponse", "id\tx\ty\tz"))
            reject(DATA, header + "\ne\t9\t10\n", true);
    }

    @Test void rejectsDuplicatesOverlapAndMissingOrUnsafeValues() {
        for (String id : List.of("", " ", "b", "\"a\tb\"", "\"a\nb\"", "a\u0000b"))
            reject(DATA.replace("a\t1", id + "\t1"), null, true);
        for (String response : List.of("", " ", "NA", " NA ", "\"a\tb\"", "\"a\nb\""))
            reject(DATA.replace("\t1\t1\t", "\t" + response + "\t1\t")
                    .replace("\t1\t5\t", "\t" + response + "\t5\t"), null, true);
        for (String prediction : List.of(PREDICT.replace("e\t10", "a\t10"), PREDICT + "e\t9\t10\n",
                PREDICT.replace("e\t10", " \t10"), "id\tx\ty\n", PREDICT + "\n"))
            reject(DATA, prediction, true);
    }

    @Test void rejectsMalformedRowsAndInvalidUtf8() throws Exception {
        for (String bad : List.of("", HEADER, DATA + "\n", DATA + "e\t1\t9\n", DATA + "e\t1\t9\t10\t11\n",
                DATA + "e\t\"bad\t9\t10\n"))
            reject(bad, null, false);
        byte[] bytes = DATA.getBytes(StandardCharsets.UTF_8);
        bytes[HEADER.length()] = (byte) 0xff;
        Path input = Files.write(dir.resolve("bad.tsv"), bytes);
        assertThrows(IOException.class, () -> ForestTable.prepare(input, null, dir, true));
        assertFalse(Files.exists(dir.resolve("train.tsv")));
    }

    @Test void validatesEveryNumericRoleAndRejectsNonzeroUnderflow() {
        for (String bad : List.of("", "NA", "NaN", "-Inf", "Infinity", "1e400", "-1e-400", "1D", "0x1.0p2", "1,3")) {
            reject(DATA.replace("a\t1", "a\t" + bad), null, false);
            reject(DATA.replace("\t8\n", "\t" + bad + "\n"), null, true);
            reject(DATA, PREDICT.replace("\t10\t", "\t" + bad + "\t"), false);
        }
    }

    @Test void checksTrainingSizeAndOutcomeVariation() {
        reject(DATA.substring(0, DATA.indexOf("d\t")), null, false);
        reject(DATA.replace("\t2\t", "\t1\t"), null, true);
        reject(DATA.replace("d\t2", "d\t3"), null, true);
        reject(DATA.replace("\t2\t", "\t1.0\t"), null, false);
        reject(HEADER + "a\t-0\t1\t2\nb\t0\t3\t4\nc\t0e-5\t5\t6\nd\t0.0\t7\t8\n", null, false);
    }

    @Test void acceptsThirtyTwoClassesAndRejectsThirtyThree() throws Exception {
        var text = new StringBuilder("id\tresponse\tx\n");
        for (int i = 1; i <= 32; i++)
            text.append("a" + i + "\t" + i + "\t0\nb" + i + "\t" + i + "\t1\n");
        reject(text + "a33\t33\t0\nb33\t33\t1\n", null, true);
        var data = prepare(text.toString(), null, true);
        assertEquals(32, data.levels().size());
        assertTrue(Files.readString(dir.resolve("train.tsv")).endsWith("R64\tC32\t1\n"));
    }

    @Test void doesNotOverwriteExistingDestinations() throws Exception {
        Path prior = Files.writeString(dir.resolve("predict.tsv"), "earlier\n");
        assertThrows(IOException.class, () -> prepare(DATA, PREDICT, true));
        assertEquals("earlier\n", Files.readString(prior));
        assertFalse(Files.exists(dir.resolve("train.tsv")));
        Path input = Files.writeString(dir.resolve("train.tsv"), DATA);
        assertThrows(IOException.class, () -> ForestTable.prepare(input, null, dir, false));
        assertEquals(DATA, Files.readString(input));
    }
}
