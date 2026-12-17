/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BorutaTableTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private static final String HEADER = "id\tresponse\tx\ty\n";
    private static final String DATA = HEADER + "a\t1\t1\t2\nb\t2\t3\t4\nc\t1\t5\t6\nd\t2\t7\t8\n";

    private ForestTable.Data prepare(String data, String names, boolean omit) throws IOException {
        Path train = Files.writeString(dir.resolve("in.tsv"), data);
        Path requested = names == null ? null : Files.writeString(dir.resolve("list.tsv"), names);
        return BorutaTable.prepare(train, requested, dir, dir, false, omit, warnings);
    }

    private Path gzip(String file, String content) throws IOException {
        Path path = dir.resolve(file);
        try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
            stream.write(content.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    @Test void appliesOrderedIntersectionBeforeOmission() throws Exception {
        String text = DATA.replace("x\ty", "x\ty\tignore").replaceAll("([0-9])\n", "$1\tNA\n");
        var data = prepare(text, "feature\ny\nmissing feature\nx\n", true);
        assertEquals(List.of("y", "x"), data.features());
        assertEquals(List.of("a", "b", "c", "d"), data.ids());
        assertEquals("id\tresponse\tX1\tX2\nR1\t1\t2\t1\nR2\t2\t4\t3\nR3\t1\t6\t5\nR4\t2\t8\t7\n",
                Files.readString(dir.resolve("train.tsv")));
        assertEquals("id\n", Files.readString(dir.resolve("omitted.tsv")));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("missing feature"));
    }

    @Test void omitsOnlyMissingSelectedValuesAndResponses() throws Exception {
        String text = DATA + "NA\t4\tNaN\t8\nb2\t\t1\t8\nc2\t1\t   \t8\nd2\tNA\t1\t8\n"
                + "e2\t1\t3\tNA\nf2\tNaN\t4\t7\ng2\t1\tNA\t1\n";
        var data = prepare(text, "feature\nx\n", true);
        assertEquals(List.of("a", "b", "c", "d", "e2"), data.ids());
        assertEquals("id\nNA\nb2\nc2\nd2\nf2\ng2\n", Files.readString(dir.resolve("omitted.tsv")));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("6 rows"));
    }

    @Test void preservesQuotesUtf8AndClassLabelsThroughGzipProjection() throws Exception {
        Path input = gzip("in.tsv.gz", "id\tresponse\t\"β \"\"x\"\"\"\t unused\n"
                + "A\t\"a \"\"b\"\"\"\t1\t3\n B\tz\t2\t3\nC\tz\t3\t3\nD\t\"a \"\"b\"\"\"\t4\t3\n"
                + "\"E \"\"5\"\"\"\tNA\t5\t3\n");
        Path names = gzip("features.tsv.gz", "feature\n\"β \"\"x\"\"\"\n");
        var data = BorutaTable.prepare(input, names, dir, dir, true, true, warnings);
        assertEquals(List.of("A", " B", "C", "D"), data.ids());
        assertEquals(List.of("β \"x\""), data.features());
        assertEquals(List.of("a \"b\"", "z"), data.levels());
        assertEquals("id\n\"E \"\"5\"\"\"\n", Files.readString(dir.resolve("omitted.tsv")));
    }

    @Test void namesRequireOneUniqueNonblankPredictorPerRow() throws Exception {
        Path list = dir.resolve("list.tsv");
        for (String bad : List.of("", "feature\n", "features\nx\n", "feature\ty\nx\tz\n", "feature\n\n",
                "feature\nx\nx\n", "feature\n \n", "feature\nx\ty\n", "feature\nid\n", "feature\nresponse\n",
                "feature\n\"x\nz\"\n", "feature\n\"unclosed\n")) {
            Files.writeString(list, bad);
            assertThrows(IOException.class, () -> BorutaTable.names(list), bad);
        }
        Files.writeString(list, "feature\nx\n x\nx \n");
        assertEquals(List.of("x", " x", "x "), BorutaTable.names(list));
    }

    @Test void rejectsEmptyIntersectionAndMalformedTrainingColumns() {
        assertThrows(IOException.class, () -> prepare(DATA, "feature\nabsent\n", true));
        assertTrue(warnings.get(0).contains("absent"));
        for (String bad : List.of("id\tresponse\tx\tx", "id\tresponse\tx\tid", "ID\tresponse\tx\ty",
                "id\tlabel\tx\ty", "id\tresponse\tx\t ", "id\tresponse\tx\t\"bad\nname\""))
            assertThrows(IOException.class, () -> prepare(DATA.replace(HEADER, bad + "\n"), "feature\nx\n", true));
        assertThrows(IOException.class, () -> prepare(DATA + "e\t3\tNA\n", "feature\nx\n", true));
        assertFalse(Files.exists(dir.resolve("train.tsv")));
    }

    @Test void validatesIdsBeforeDroppingIncompleteRows() {
        for (String id : List.of("a", "", "  ", "\"e\tf\"", "\"a\nb\""))
            assertThrows(IOException.class, () -> prepare(DATA + id + "\tNA\t1\t2\n", null, true));
        assertThrows(IOException.class, () -> prepare(DATA + "g\t1\tNA\t3\ng\t1\t3\tNA\n", null, true));
        assertFalse(Files.exists(dir.resolve("omitted.tsv")));
    }

    @Test void omissionStillRequiresValidNumericDataAndEnoughRows() throws Exception {
        for (String token : List.of("Inf", "-Infinity", "1e400", "0x1.0p2", "missing", "na"))
            assertThrows(IOException.class, () -> prepare(DATA + "g\t1\t" + token + "\t8\n", null, true));
        assertThrows(IOException.class, () -> prepare(DATA.replace("d\t2", "d\tNA"), null, true));
        try (var files = Files.list(dir)) {
            assertEquals(List.of("in.tsv"), files.map(p -> p.getFileName().toString()).toList());
        }
    }

    @Test void omissionMustBeExplicit() throws Exception {
        for (String list : new String[]{null, "feature\nx\n"})
            assertThrows(IOException.class, () -> prepare(DATA + "g\t1\tNA\t2\n", list, false));
        var data = prepare(DATA, null, false);
        assertEquals(List.of("x", "y"), data.features());
        assertFalse(Files.exists(dir.resolve("omitted.tsv")));
        assertTrue(warnings.isEmpty());
    }
}
