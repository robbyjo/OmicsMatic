/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PubChemCliTest {
    @TempDir Path dir;
    private Path reference;

    // Synthetic records deliberately give each mass field a distinct value.
    private static final String PROPERTY = """
            {"CID":7470,"MolecularFormula":"C5H8O2","Title":"Example Alpha",
             "IUPACName":"example-1-ol","MonoisotopicMass":"100",
             "ExactMass":"100.01","MolecularWeight":"101"}
            """;
    private static final String SYNONYMS = """
            {"InformationList":{"Information":[
              {"CID":7470,"Synonym":["Alpha alias","Example A"]}]}}
            """;
    private static final String HEADER = "row_id\tcid\tname\tformula\tmass\n";
    private static final String ROW = "one\t7470\tExample Alpha\tC5H8O2\t100\n";

    private void properties(String records) throws IOException {
        Files.writeString(reference.resolve("properties.json"),
                "{\"PropertyTable\":{\"Properties\":[" + records + "]}}");
    }

    @BeforeEach void offlineSnapshot() throws IOException {
        reference = Files.createDirectory(dir.resolve("reference"));
        properties(PROPERTY);
        Files.writeString(reference.resolve("synonyms.json"), SYNONYMS);
    }

    private String invoke(int exit, String... args) throws Exception {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = PubChemCli.run(args, stream, stream);
            String message = log.toString(UTF_8);
            assertEquals(exit, actual, message);
            return message;
        }
    }

    private Path audit(int exit, String name, String mass, String table, String... extra) throws Exception {
        Path target = dir.resolve(name);
        Path input = Files.writeString(dir.resolve(name + ".tsv"), table);
        var args = new ArrayList<>(List.of("--input", input.toString(), "--reference",
                reference.toString(), "--mass", mass, "--ppm", "5", "--out", target.toString()));
        Collections.addAll(args, extra);
        String log = invoke(exit, args.toArray(String[]::new));
        if (exit != 0) {
            String warning = exit == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.contains(warning), log);
            assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains(warning));
            assertTrue(Files.readString(target.resolve("analysis-status.json")).contains(
                    exit == 3 ? "skipped" : "failed"));
            assertFalse(Files.exists(target.resolve("audit.tsv")));
            assertFalse(Files.exists(target.resolve("work")));
        }
        return target;
    }

    private static Map<String, Map<String, String>> rows(Path output) throws IOException {
        var format = CSVFormat.DEFAULT.builder().setDelimiter('\t').setHeader().setSkipHeaderRecord(true).get();
        var records = new LinkedHashMap<String, Map<String, String>>();
        try (var reader = Files.newBufferedReader(output.resolve("audit.tsv"));
             var parser = format.parse(reader)) {
            assertTrue(parser.getHeaderNames().containsAll(List.of("row_id", "cid", "status",
                    "name_match", "formula_match", "mass_match", "mass_ppm")));
            for (var row : parser) {
                assertTrue(row.isConsistent());
                assertNull(records.put(row.get("row_id"), row.toMap()), "Duplicate output row");
            }
        }
        return records;
    }

    private static void matches(Map<String, String> row, String status, String name, String formula, String mass) {
        assertNotNull(row);
        assertEquals(List.of(status, name, formula, mass),
                List.of(row.get("status"), row.get("name_match"), row.get("formula_match"), row.get("mass_match")));
    }

    @Test void usageIncludesOfflineInputsAndMassChoice() throws Exception {
        String help = invoke(0, "--help");
        for (String option : List.of("--input", "--reference", "--mass", "--ppm", "--out"))
            assertTrue(help.contains(option), help);
    }

    @Test void signedPpmAtBothInclusiveBoundariesAndJustOutside() throws Exception {
        String table = HEADER
                + "a\t7470\texample   ALPHA\tC5 H8 O2\t100.0005\n"
                + "b\t7470\tEXAMPLE-1-OL\tC5H8O2\t99.9995\n"
                + "c\t7470\tAlpha alias\tC5H8O2\t99.999499\n"
                + "d\t7470\tExample A\tC5H8O2\t100.000501\n";
        Path output = audit(0, "limits", "monoisotopic", table);
        var r = rows(output);
        assertEquals(Set.of("a", "b", "c", "d"), r.keySet());
        matches(r.get("a"), "MATCH", "true", "true", "true");
        matches(r.get("b"), "MATCH", "true", "true", "true");
        matches(r.get("c"), "REVIEW", "true", "true", "false");
        matches(r.get("d"), "REVIEW", "true", "true", "false");
        assertEquals(5, Double.parseDouble(r.get("a").get("mass_ppm")), 1e-12);
        assertEquals(-5, Double.parseDouble(r.get("b").get("mass_ppm")), 1e-12);
        assertTrue(Double.parseDouble(r.get("c").get("mass_ppm")) < -5);
        assertTrue(Double.parseDouble(r.get("d").get("mass_ppm")) > 5);
        assertFalse(Files.readString(output.resolve("WARNINGS.md")).isBlank());
    }

    @Test void massFieldsCannotSubstituteForOneAnother() throws Exception {
        String table = HEADER + ROW
                + "two\t7470\tExample Alpha\tC5H8O2\t100.01\n"
                + "three\t7470\tExample Alpha\tC5H8O2\t101\n";
        for (var pair : Map.of("monoisotopic", "one", "exact", "two", "average", "three").entrySet()) {
            var result = rows(audit(0, pair.getKey(), pair.getKey(), table));
            assertEquals(3, result.size());
            for (var entry : result.entrySet()) {
                boolean selected = entry.getKey().equals(pair.getValue());
                matches(entry.getValue(), selected ? "MATCH" : "REVIEW", "true", "true",
                        Boolean.toString(selected));
            }
            assertEquals(0.0, Double.parseDouble(result.get(pair.getValue()).get("mass_ppm")), 1e-12);
        }
    }

    @Test void missingValuesAndMetadataCannotHideMismatches() throws Exception {
        String table = "row_id\tcid\tname\tformula\tmass\tsource\tcandidate\tlist_name\n"
                + "partial\t7470\tNA\tC5H8O2\t100\tExample A\tExample A\tExample A\n"
                + "wrong\t7470\tAlpha\tNA\t100\tNA\tNA\tExample Alpha\n"
                + "case\t7470\tExample A\tc5H8O2\tNA\tNA\tNA\tNA\n"
                + "other\t7471\tExample Alpha\tC5H8O2\t100\tNA\tNA\tNA\n";
        Path output = audit(0, "partial", "monoisotopic", table);
        var r = rows(output);
        assertEquals(4, r.size());
        matches(r.get("partial"), "INCOMPLETE", "NA", "true", "true");
        matches(r.get("wrong"), "REVIEW", "false", "NA", "true");
        matches(r.get("case"), "REVIEW", "true", "false", "NA");
        matches(r.get("other"), "NO_RECORD", "NA", "NA", "NA");
        assertEquals("NA", r.get("case").get("mass_ppm"));
        assertFalse(Files.readString(output.resolve("WARNINGS.md")).isBlank());
    }

    @Test void invalidCidsStayVisibleWithOriginalSpelling() throws Exception {
        var bad = List.of("07470", "7470 ", " 7470", "7470\u00a0\u00a0", "C01546", "7470.0");
        var table = new StringBuilder(HEADER).append(ROW);
        for (int i = 0; i < bad.size(); i++) {
            table.append("bad").append(i).append('\t').append(bad.get(i))
                    .append("\tExample Alpha\tC5H8O2\t100\n");
        }
        Path output = audit(0, "ids", "monoisotopic", table.toString());
        var r = rows(output);
        assertEquals(1 + bad.size(), r.size());
        matches(r.get("one"), "MATCH", "true", "true", "true");
        for (int i = 0; i < bad.size(); i++) {
            var row = r.get("bad" + i);
            matches(row, "INVALID_CID", "NA", "NA", "NA");
            assertEquals(bad.get(i), row.get("cid"));
        }
        assertFalse(Files.readString(output.resolve("WARNINGS.md")).isBlank());
    }

    @Test void duplicateRowIdsOrNonNumericMeasurementsFailWithoutPartialTable() throws Exception {
        audit(2, "duplicate", "exact", HEADER + ROW + ROW.replace("7470", "7471"));
        audit(2, "badMass", "exact", HEADER + ROW + "two\t7470\tNA\tNA\tnot-a-number\n");
        audit(2, "nan", "exact", HEADER + ROW.replace("100", "NaN"));
    }

    @Test void ambiguousOrMalformedCacheFailsInsteadOfChoosingFirst() throws Exception {
        properties(PROPERTY + "," + PROPERTY);
        audit(2, "ambiguous", "exact", HEADER + ROW);
        Files.writeString(reference.resolve("properties.json"), "{");
        audit(2, "malformed", "exact", HEADER + ROW);
        properties(PROPERTY);
        Files.writeString(reference.resolve("synonyms.json"), "{");
        audit(2, "malformedNames", "exact", HEADER + ROW);
    }

    @Test void requiredFilesAreNeverFetchedImplicitly() throws Exception {
        audit(3, "taxonomy", "monoisotopic", HEADER + ROW, "--taxonomy", "true");
        Files.delete(reference.resolve("synonyms.json"));
        audit(3, "names", "monoisotopic", HEADER + ROW);
        Files.writeString(reference.resolve("synonyms.json"), SYNONYMS);
        Files.delete(reference.resolve("properties.json"));
        audit(3, "properties", "monoisotopic", HEADER + ROW);
    }
}
