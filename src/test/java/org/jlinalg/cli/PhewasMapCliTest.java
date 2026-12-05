/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PhewasMapCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream terminal = new ByteArrayOutputStream();
    static final String MAP = "vocabulary_id\tcode\tphecode\nICD9CM\t250.00\t01.10\n"
            + "ICD9CM\t250.00\t01\nICD9CM\t250.00\t01.10\nICD9CM\t250.0\t02\nICD10\t250.00\t03\n";
    static final String ROLLUP = "code\tphecode_unrolled\n01.10\t01\n01.10\t01.10\n01\t01\n02\t02\n";

    String file(String name, String data) throws IOException {
        Path path = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var zip = new GZIPOutputStream(Files.newOutputStream(path))) {
                zip.write(data.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, data);
        return path.toString();
    }

    int run(String name, String... options) {
        var command = new ArrayList<>(List.of("map-codes", "--out", dir.resolve(name).toString()));
        command.addAll(List.of(options));
        try (var log = new PrintStream(terminal)) {
            return PhewasMapCli.run(command.toArray(String[]::new), log, log);
        }
    }

    String output(String name, String file) throws IOException {
        return Files.readString(dir.resolve(name).resolve(file));
    }

    @Test void preservesLiteralCodesAndReleasedJoinOrderWithDistinctOptions() throws IOException {
        String events = file("codes.tsv", "code\tvocabulary_id\tperson\n250.00\tICD9CM\tA\n250.0\tICD9CM\tA\n"
                + "250.00\tICD9CM\tA\n250.00\tICD10\tB\n250\tICD9CM\tC\n250\tICD9CM\tD\n");
        String map = file("map.tsv.gz", MAP);
        String roll = file("roll.tsv.gz", ROLLUP);
        assertEquals(0, run("direct", "--input", events, "--map", map, "--rollup", "false"));
        assertEquals("person\tphecode\nA\t01.10\nA\t01\nA\t02\nB\t03\n", output("direct", "results/mapped.tsv"));
        assertEquals("vocabulary_id\tcode\tinput_rows\nICD9CM\t250\t2\n", output("direct", "results/unmapped.tsv"));
        assertEquals(0, run("rolled", "--input", events, "--map", map, "--rollup-map", roll));
        assertEquals("person\tphecode\nA\t01\nA\t01.10\nA\t02\n", output("rolled", "results/mapped.tsv"));
        assertTrue(output("rolled", "WARNINGS.md").contains("1 direct mappings had no hierarchy entry"));
        assertTrue(output("rolled", "manifest.yaml").contains("unmapped_input_rows: 2"));
        assertEquals(0, run("multiplicity", "--input", events, "--map", map, "--rollup-map", roll, "--distinct", "false"));
        String expanded = "A\t01\nA\t01.10\nA\t01\nA\t01\nA\t01.10\n";
        assertEquals("person\tphecode\n" + expanded + "A\t02\n" + expanded, output("multiplicity", "results/mapped.tsv"));
        assertEquals(0, run("direct-mult", "--input", events, "--map", map, "--rollup", "false", "--distinct", "false"));
        assertEquals("person\tphecode\nA\t01.10\nA\t01\nA\t01.10\nA\t02\nA\t01.10\nA\t01\nA\t01.10\nB\t03\n",
                output("direct-mult", "results/mapped.tsv"));
    }

    @Test void preservesQuotedMetadataOriginalColumnOrderAndGzipEvents() throws IOException {
        String events = file("quoted.tsv.gz", "encounter\tcode\tvocabulary_id\tnote\n00\t250.0\tICD9CM\t"
                + "\"tab\twith \"\"quote\"\"\nand newline\"\n");
        assertEquals(0, run("quoted", "--input", events, "--map", file("map", MAP), "--rollup", "false"));
        assertEquals("encounter\tnote\tphecode\n00\t\"tab\twith \"\"quote\"\"\nand newline\"\t02\n",
                output("quoted", "results/mapped.tsv"));
        assertFalse(Files.exists(dir.resolve("quoted/WARNINGS.md")));
    }

    @Test void emitsAValidEmptyInnerJoinWithActionableWarningAndNoOutputOverwrite() throws IOException {
        String events = file("unknown", "vocabulary_id\tcode\nICD10\t000.00\n");
        String map = file("map", MAP);
        assertEquals(0, run("empty", "--input", events, "--map", map, "--rollup", "false"));
        assertEquals("phecode\n", output("empty", "results/mapped.tsv"));
        assertEquals("vocabulary_id\tcode\tinput_rows\nICD10\t000.00\t1\n", output("empty", "results/unmapped.tsv"));
        String warning = output("empty", "WARNINGS.md");
        assertTrue(warning.contains("no rows"));
        assertEquals(2, run("empty", "--input", events, "--map", map, "--rollup", "false"));
        assertEquals(warning, output("empty", "WARNINGS.md"));
    }

    @Test void rejectsAmbiguousInputsAndStaleReferenceLayouts() throws IOException {
        String good = file("events.tsv", "vocabulary_id\tcode\nICD9CM\t250.0\n");
        String extra = file("map-extra", "vocabulary_id\tcode\tphecode\tdescription\nICD9CM\t250.0\t02\tx\n");
        assertEquals(2, run("extra", "--input", good, "--map", extra, "--rollup", "false"));
        assertTrue(output("extra", "WARNINGS.md").contains("exactly"));
        String map = file("map", MAP);
        String duplicate = file("duplicate", "code\tcode\tvocabulary_id\n1\t1\tICD9CM\n");
        assertEquals(2, run("dupe", "--input", duplicate, "--map", map, "--rollup", "false"));
        String collision = file("collision","code\tvocabulary_id\tphecode\n250.0\tICD9CM\told\n");
        assertEquals(2, run("collisionOut", "--input", collision, "--map", map, "--rollup", "false"));
        String shortRow = file("bad-width", "code\tvocabulary_id\n250.0\tICD9CM\nmore\n");
        assertEquals(2, run("bad", "--input", shortRow, "--map", map, "--rollup", "false"));
        for (String n : List.of("extra", "dupe", "collisionOut", "bad")) {
            assertTrue(output(n,"WARNINGS.md").startsWith("FAIL2."));
            assertFalse(Files.exists(dir.resolve(n).resolve("results")));
        }
    }

    @Test void missingReferenceSkipsAndMalformedOptionsFail() throws IOException {
        String good = file("events", "vocabulary_id\tcode\nICD10\t20\n");
        assertEquals(3, run("missing", "--input", good, "--reference", dir.resolve("missing-tables").toString(),
                "--vocabulary", "international"));
        assertTrue(output("missing", "WARNINGS.md").contains("phecode_map_icd10.tsv"));
        assertFalse(Files.exists(dir.resolve("missing/results")));
        assertEquals(2, run("conflict", "--input", good, "--map", file("map", MAP), "--vocabulary", "clinical"));
        assertEquals(2, run("bool", "--input", good, "--rollup", "yes"));
        assertEquals(2, run("dupeFlag", "--input", good, "--input", good));
        assertFalse(Files.exists(dir.resolve("dupeFlag")));
        try (var log = new PrintStream(terminal)) {
            assertEquals(0, PhewasMapCli.run(new String[]{"map-codes", "--help"}, log, log));
            assertTrue(terminal.toString().contains("--distinct true|false"));
        }
    }

    @Test void rejectsAlteredOfficialTablesAndAcceptsAnExplicitCustomMapping() throws IOException {
        String input = file("events", "vocabulary_id\tcode\nICD9CM\t250.0\n");
        String custom = file("phecode_map.tsv.gz", MAP);
        assertEquals(2, run("altered", "--input", input, "--reference", dir.toString(), "--rollup", "false"));
        String warning = output("altered", "WARNINGS.md");
        assertTrue(warning.contains("reference checksum mismatch"));
        assertTrue(warning.contains("--map"));
        assertFalse(Files.exists(dir.resolve("altered/results")));
        assertEquals(0, run("explicit", "--input", input, "--map", custom, "--rollup", "false"));
        assertEquals("phecode\n02\n", output("explicit", "results/mapped.tsv"));
    }

    @Test void preservesLiteralEmptyInternationalPhecodesUntilTheHierarchyJoin() throws IOException {
        String input = file("events", "id\tvocabulary_id\tcode\nA\tICD10\tA.0\nB\tICD10\tB.0\n");
        String map = file("map", "vocabulary_id\tcode\tphecode\nICD10\tA.0\t\nICD10\tB.0\t01\nICD10\tB.0\t\n");
        String hierarchy = file("hierarchy", "code\tphecode_unrolled\n01\t01\n");
        assertEquals(0, run("raw", "--input", input, "--map", map, "--rollup", "false"));
        assertEquals("id\tphecode\nA\t\nB\t01\nB\t\n", output("raw", "results/mapped.tsv"));
        assertTrue(output("raw", "WARNINGS.md").contains("2 direct mappings had a literal empty phecode"));
        assertEquals(0, run("roll", "--input", input, "--map", map, "--rollup-map", hierarchy));
        assertEquals("id\tphecode\nB\t01\n", output("roll", "results/mapped.tsv"));
        assertTrue(output("roll", "manifest.yaml").contains("unmatched_rollup_mappings: 2"));
        assertTrue(output("roll", "manifest.yaml").contains("empty_direct_phecodes: 2"));
        assertEquals("vocabulary_id\tcode\tinput_rows\n", output("roll", "results/unmapped.tsv"));
    }
}
