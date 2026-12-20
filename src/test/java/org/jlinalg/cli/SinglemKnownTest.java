/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SinglemKnownTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private static final String PROFILE = "sample\tcoverage\ttaxonomy\n";
    private static final String META = "flat_name\tafter_total_bases\n";
    private static final String A = META + "A\t1000000000\n";
    private static final String HEADER = "flat_name\troot_coverage\tspecies_coverage\tspecies_annotation"
            + "\tspeciesfrac\tafter_total_bases\tretained";

    private long run(String profiles, String samples) throws IOException {
        return SinglemKnown.calculate(Files.writeString(dir.resolve("profiles"), profiles),
                Files.writeString(dir.resolve("samples"), samples), dir, warnings);
    }

    private List<String> fractions() throws IOException {
        return Files.readAllLines(dir.resolve("fractions.tsv"));
    }

    private Map<String, String> summary() throws IOException {
        var rows = Files.readAllLines(dir.resolve("summary.tsv"));
        assertEquals("metric\tvalue", rows.remove(0));
        var map = new LinkedHashMap<String, String>();
        for (String row : rows) {
            String[] pair = row.split("\t", -1);
            assertEquals(2, pair.length);
            assertNull(map.put(pair[0], pair[1]));
        }
        return map;
    }

    private Path gzip(String name, String text) throws IOException {
        Path path = dir.resolve(name + ".gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
            stream.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    @Test void cutoffsAreInclusiveAndPooledCoverageIsNotASampleMean() throws Exception {
        String profiles = PROFILE + "A\t25\tRoot; d__Bacteria; s__a\nA\t25\tRoot\n"
                + "B\t150\tRoot\nC\t49.99\ts__c\nD\t5e1\ts__d\n";
        String samples = "note\tafter_total_bases\tflat_name\nx\t1000000000\tA\n"
                + "x\t1500000000\tB\nx\t1000000000\tC\nx\t999999999\tD\n";
        assertEquals(2, run(profiles, samples));
        assertEquals(List.of(HEADER, "A\t50.0\t25.0\t50.0\t50.0\t1000000000\ttrue",
                "B\t150.0\t0.0\t0.0\t0.0\t1500000000\ttrue",
                "C\t49.99\t49.99\t100.0\t100.0\t1000000000\tfalse",
                "D\t50.0\t50.0\t100.0\t100.0\t999999999\tfalse"), fractions());
        var stats = summary();
        assertEquals("2", stats.get("retained_samples"));
        assertEquals("1", stats.get("below_coverage"));
        assertEquals("1", stats.get("below_bases"));
        assertEquals("12.5", stats.get("pooled_percent"));
        assertEquals("25.0", stats.get("average_percent"));
    }

    @Test void authorsRoundEachLineBeforeSummingAndUseLiteralSpeciesSubstring() throws Exception {
        assertEquals(1, run(PROFILE + "A\t1\ts__a\nA\t1\tprefixs__b\nA\t1\tRoot; s__\nA\t297\tRoot\n", A));
        assertEquals("A\t300.0\t3.0\t1.0\t0.99999999\t1000000000\ttrue", fractions().get(1));
        assertEquals("3", summary().get("species_rows"));
        assertEquals("1", summary().get("empty_species_rows"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("empty s__")));
    }

    @Test void mergedGzipKeepsColumnNamesAndRoundsTiesToEven() throws Exception {
        Path matrix = gzip("profiles", "Lineage\tZ_R1\tA\ns__a\t1\t3\nRoot\t51199\t51197\n");
        Path meta = gzip("samples", A + "Z\t1000000001\n");
        assertEquals(1, SinglemKnown.calculate(matrix, meta, dir, warnings));
        var output = fractions();
        String[] first = output.get(1).split("\t");
        String[] second = output.get(2).split("\t");
        assertEquals("Z_R1", first[0]);
        assertEquals(0.001953125, Double.parseDouble(first[3]));
        assertEquals(0.00195312, Double.parseDouble(first[4]));
        assertEquals("NA", first[5]);
        assertEquals("false", first[6]);
        assertEquals(0.005859375, Double.parseDouble(second[3]));
        assertEquals(0.00585938, Double.parseDouble(second[4]));
        assertEquals("Z\tNA\tNA\tNA\tNA\t1000000001\tfalse", output.get(3));
        assertEquals("1", summary().get("profile_only"));
        assertEquals("1", summary().get("metadata_only"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("profile-only")));
    }

    @Test void zeroCoverageIsUndefinedAndNoPassingSampleIsExplicit() throws Exception {
        assertEquals(0, run("Lineage\tA\ns__one\t0\nRoot\t0.0\n", A));
        assertEquals("A\t0.0\t0.0\tNA\tNA\t1000000000\tfalse", fractions().get(1));
        assertEquals("1", summary().get("zero_coverage"));
        assertEquals("NA", summary().get("pooled_percent"));
        assertEquals("NA", summary().get("average_percent"));
        assertTrue(warnings.stream().anyMatch(s -> s.startsWith("NO_RESULT")));
    }

    @Test void decimalCoverageSumAtTheCutoff() throws Exception {
        StringBuilder table = new StringBuilder(PROFILE);
        for (int i = 0; i < 5000; i++) table.append("A\t0.01\ts__").append(i).append('\n');
        assertEquals(1, run(table.toString(), A));
        assertEquals("A\t50.0\t50.0\t100.0\t100.0\t1000000000\ttrue", fractions().get(1));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "NA", "-1", "1e999", "1e-999", "4d", "NaN", "Infinity", " 2", "0x1.1p1"})
    void malformedCoverageFailsEvenAtHigherRanks(String bad) {
        assertThrows(IOException.class, () -> run(PROFILE + "A\t" + bad + "\tRoot\n", A));
        assertThrows(IOException.class, () -> run("Lineage\tA\nRoot\t" + bad + "\n", A));
        assertFalse(Files.exists(dir.resolve("fractions.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "unknown\tcoverage\ttaxonomy\n", PROFILE + "A\t3\t\n",
            PROFILE + " A\t3\tRoot\n", PROFILE + "A\t3\tRoot\nA\t5\tRoot\n",
            PROFILE + "A\t4\tRoot\nB\t2\tRoot\nA\t5\ts__a\n", PROFILE + "A\t1\n",
            "Lineage\tA\tA\n", "Lineage\tA\ns__a\t2\ns__a\t1\n", "Lineage\tA\nRoot\t1\t1\n",
            "Lineage\tA\tB\ns__x\t2\n"})
    void ambiguousLabelsAndShapesFail(String malformed) {
        assertThrows(IOException.class, () -> run(malformed, A));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "flat_name\twrong\n", META + "A\t-1\n", META + "A\t1.5\n",
            META + "A\t\n", META + "A\t9223372036854775808\n", A + "A\t0\n", META + "A \t3\n",
            "flat_name\tflat_name\tafter_total_bases\n"})
    void invalidSampleTableFails(String samples) {
        assertThrows(IOException.class, () -> run(PROFILE + "A\t1\tRoot\n", samples));
    }
}
