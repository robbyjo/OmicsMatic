/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class StringExtractCliTest {
    @TempDir Path dir;

    private Path input(String content) throws IOException {
        return Files.writeString(dir.resolve("input names.tsv"), content);
    }

    private Path run(int code, Path input, String... settings) throws IOException {
        Path dest = dir.resolve("labels " + UUID.randomUUID());
        var args = new ArrayList<>(List.of("enrichment-tools", "str-extract", "--input", input.toString(),
                "--column", "label", "--out", dest.toString()));
        args.addAll(List.of(settings));
        args.addAll(List.of("--no-config", "--no-log"));
        var capture = new ByteArrayOutputStream();
        try (var stream = new PrintStream(capture, true, UTF_8)) {
            assertEquals(code, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), capture::toString);
        }
        String status = Files.readString(dest.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + code), status);
        assertFalse(Files.exists(dest.resolve("work")));
        Path labels = dest.resolve("labels.tsv");
        assertEquals(code == 0, Files.isRegularFile(labels));
        if (code == 0) {
            String manifest = Files.readString(dest.resolve("manifest.yaml"));
            assertTrue(manifest.contains(FollowupSupport.hash(input)));
            assertTrue(manifest.contains(FollowupSupport.hash(labels)));
        } else {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(capture.toString(UTF_8).contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        }
        return dest;
    }

    private List<List<String>> read(Path dest) throws IOException {
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
        try (var parser = AnalysisFileSupport.open(dest.resolve("labels.tsv"), format)) {
            assertEquals(List.of("row", "value", "match", "matched"), parser.getHeaderNames());
            return parser.getRecords().stream().map(row -> row.toList()).toList();
        }
    }

    @Test void paperPatternSkipsLeadingHyphensAndStopsAfterFirstRun() throws IOException {
        Path src = input("id\tlabel\n1\tABC-D-E\n2\t--ABC-D\n3\t----\n4\t\n5\t  A–B -C\n6\tABC-D-E\n");
        Path dest = run(0, src, "--pattern", "[^-]+");
        assertEquals(List.of(
                List.of("1", "ABC-D-E", "ABC", "true"),
                List.of("2", "--ABC-D", "ABC", "true"),
                List.of("3", "----", "", "false"),
                List.of("4", "", "", "false"),
                List.of("5", "  A–B -C", "  A–B ", "true"),
                List.of("6", "ABC-D-E", "ABC", "true")), read(dest));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("2 values had no match"));
    }

    @Test void missingnessRequiresAnExplicitToken() throws IOException {
        Path src = input("label\nNA\nNA-other\n---\n");
        assertEquals("true", read(run(0, src, "--pattern", "[^-]+")).get(0).get(3));
        Path dest = run(0, src, "--pattern", "[^-]+", "--na-value", "NA");
        assertEquals(List.of(List.of("1", "NA", "", "NA"), List.of("2", "NA-other", "NA", "true"),
                List.of("3", "---", "", "false")), read(dest));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("missing values"));
    }

    @Test void fixedIsLiteralAndCaseSensitive() throws IOException {
        Path src = input("label\nxxA.+?xx\nxxa.+?xx\nAAxyz\n");
        assertEquals(List.of(List.of("1", "xxA.+?xx", "A.+?", "true"),
                List.of("2", "xxa.+?xx", "", "false"), List.of("3", "AAxyz", "", "false")),
                read(run(0, src, "--fixed", "A.+?")));
    }

    @Test void rangesUseUnicodeCodePointsAndPreserveQuotesAndMultilineData() throws IOException {
        Path src = dir.resolve("compressed.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(src))) {
            stream.write("label\n\"a\t\"\"😄A3_B!C\nz\"\n".getBytes(UTF_8));
        }
        Path dest = run(0, src, "--pattern", "[A-Z0-9_😀-😇]+");
        assertEquals(List.of(List.of("1", "a\t\"😄A3_B!C\nz", "😄A3_B", "true")), read(dest));
        assertFalse(Files.exists(dest.resolve("WARNINGS.md")));
    }

    @Test void escapedClassPunctuationAndTabsAreLiteral() throws IOException {
        Path src = input("label\n\"a[&^-]\\\tb\"\n");
        Path dest = run(0, src, "--pattern", "[\\[\\&\\^\\-\\]\\\\\\t]+");
        assertEquals(List.of(List.of("1", "a[&^-]\\\tb", "[&^-]\\\t", "true")), read(dest));
    }

    @Test void headerOnlyInputHasAWarningAndAnEmptyTable() throws IOException {
        Path dest = run(0, input("label\n"), "--pattern", "[0-9]+");
        assertTrue(read(dest).isEmpty());
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("No data rows"));
    }

    @Test void rejectUnsupportedExpressionsAndConflictingModes() throws IOException {
        Path src = input("label\nabc\n");
        for (String pattern : List.of(".*", "[a]*", "[]+", "[^]+", "[a]+[b]+", "[z-a]+",
                "[a-b-c]+", "[a&&b]+", "[\\d]+", "[\\]+", "[[abc]]+"))
            run(2, src, "--pattern", pattern);
        run(2, src, "--pattern", "[abc]+", "--fixed", "a");
        run(2, src);
    }

    @Test void missingSourceSkipsAndMalformedTablesPublishNoPartialLabels() throws IOException {
        run(3, dir.resolve("absent.tsv"), "--pattern", "[^-]+");
        run(2, input("other\nA\n"), "--pattern", "[^-]+");
        run(2, input("label\tlabel\nA\tB\n"), "--pattern", "[^-]+");
        run(2, input("label\tid\nA\t1\nB\n"), "--pattern", "[^-]+");
    }
}
