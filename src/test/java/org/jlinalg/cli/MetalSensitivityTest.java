/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.UUID;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class MetalSensitivityTest {
    @TempDir Path temp;
    private static final String COHORTS = "analysis cohort file";
    private static final String EXCLUSIONS = "analysis panel exclude";

    private String table(String name, String header, String... rows) throws IOException {
        String text = header + "\n" + String.join("\n", rows) + "\n";
        return Files.writeString(temp.resolve(name), text.replace(' ', '\t')).toString();
    }

    private String study(String name, String... rows) throws IOException {
        return table(name, MetalNative.INPUT, rows);
    }

    private Path run(int expected, String scheme, String... options) throws IOException {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--scheme", scheme, "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, MetalNative.run(args.toArray(String[]::new), console, console), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            if (Files.exists(out)) {
                try (var files = Files.walk(out)) {
                    assertEquals(List.of(), files.filter(p -> p.toString().endsWith(".tsv")).toList());
                }
                assertFalse(Files.exists(out.resolve("analysis-1")));
            }
        }
        return out;
    }

    private static List<CSVRecord> rows(Path root, String name) throws IOException {
        try (var table = PhmTables.open(root.resolve(name))) {
            return table.getRecords();
        }
    }

    private static CSVRecord marker(Path dir, String name, String id) throws IOException {
        var found = rows(dir, name).stream().filter(r -> r.get("MarkerName").equals(id)).toList();
        assertEquals(1, found.size(), id);
        return found.get(0);
    }

    private static void samePool(Path expected, Path actual, boolean post) throws IOException {
        for (String file : List.of("primary.tsv", "control.tsv"))
            assertEquals(-1L, Files.mismatch(expected.resolve(file), actual.resolve(file)), file);
        assertEquals(post, Files.exists(actual.resolve("post-gc.tsv")));
        if (post) assertEquals(-1L, Files.mismatch(expected.resolve("post-gc.tsv"), actual.resolve("post-gc.tsv")));
    }

    @Test void interleavedAnalysesKeepTheirOwnCohortsAndFirstSeenOrder() throws IOException {
        String a = study("a.tsv", "x A C .2 - 100 .1 - +");
        String b = study("b.tsv", "x C A .1 - 200 .1 - +");
        String c = study("c.tsv", "x A C 2 - 300 .5 - +");
        String d = study("d.tsv", "x A C 4 - 400 .5 - +");
        String manifest = table("cohorts.tsv", COHORTS, "Z West a.tsv", "A East c.tsv",
                "Z East b.tsv", "A West d.tsv");
        Path batch = run(0, "stderr", "--cohorts", manifest);
        var runs = rows(batch, "runs.tsv");
        assertEquals(List.of("Z", "A"), runs.stream().map(r -> r.get("analysis")).toList());
        for (var row : runs) {
            assertEquals("full", row.get("panel"));
            assertEquals("2", row.get("cohorts"));
            assertEquals("1", row.get("markers"));
        }
        assertEquals(List.of("West", "East", "East", "West"),
                rows(batch, "membership.tsv").stream().map(r -> r.get("cohort")).toList());
        samePool(run(0, "stderr", "--inputs", a, b), batch.resolve("analysis-1/full"), false);
        samePool(run(0, "stderr", "--inputs", c, d), batch.resolve("analysis-2/full"), false);
        assertFalse(Files.exists(batch.resolve("analysis-1/panel-1")));
    }

    @Test void explicitExclusionsRemapGcAndCompareOnlyPrimaryEstimates() throws IOException {
        String a = study("a.tsv", "x A C 1 - 100 .5 - +", "private A C .1 - 100 .5 - +");
        String b = study("b.tsv", "x A C 4 - 200 1 - +");
        String c = study("c.tsv", "x A C -2 - 300 1 - +");
        String manifest = table("cohorts.tsv", COHORTS + " gc", "Trait A a.tsv 4", "Trait B b.tsv 9",
                "Trait C c.tsv 16");
        String panels = table("omit.tsv", EXCLUSIONS, "Trait West A", "Trait East B", "Trait East A");
        Path batch = run(0, "stderr", "--cohorts", manifest, "--exclusions", panels, "--post-gc", "4");
        Path one = batch.resolve("analysis-1/panel-1"), two = batch.resolve("analysis-1/panel-2");
        samePool(run(0, "stderr", "--inputs", a, b, c, "--gc", "4,9,16", "--post-gc", "4"),
                batch.resolve("analysis-1/full"), true);
        samePool(run(0, "stderr", "--inputs", b, c, "--gc", "9,16", "--post-gc", "4"), one, true);
        samePool(run(0, "stderr", "--inputs", c, "--gc", "16", "--post-gc", "4"), two, true);
        assertEquals(List.of("full", "West", "East"),
                rows(batch, "runs.tsv").stream().map(r -> r.get("panel")).toList());
        var members = rows(batch, "membership.tsv");
        assertEquals(6, members.size());
        assertEquals(List.of("1:B", "2:C"), members.stream().filter(r -> r.get("panel").equals("West"))
                .map(r -> r.get("position") + ":" + r.get("cohort")).toList());
        var retained = marker(one, "comparison.tsv", "x");
        assertEquals("RETAINED", retained.get("status"));
        assertEquals("3", retained.get("full_cohorts"));
        assertEquals("2", retained.get("retained_cohorts"));
        // Corrected precisions are 1/9 and 1/16 for the two retained studies.
        assertEquals(46.0 / 25, Double.parseDouble(retained.get("retained_effect")), 1e-12);
        assertEquals(23.0 / 30, Double.parseDouble(retained.get("retained_z")), 1e-12);
        assertEquals(2, rows(one, "comparison.tsv").size());
        var omitted = marker(one, "comparison.tsv", "private");
        assertEquals("OMITTED_ONLY", omitted.get("status"));
        assertEquals("1", omitted.get("full_cohorts"));
        assertEquals("0", omitted.get("retained_cohorts"));
        for (String field : List.of("retained_effect", "retained_z", "retained_log10P", "retained_Q",
                "retained_I2", "delta_effect", "delta_z", "delta_log10P", "sign_change"))
            assertEquals("NA", omitted.get(field), field);
    }

    @Test void leaveOneOutRecomputesSignedSampleSizeScoresForEachRemainingStudy() throws IOException {
        String a = study("a.tsv", "gene - - + .04550026389635842 100 - - +");
        String b = study("b.tsv", "gene - - - .31731050786291415 400 - - +");
        String manifest = table("cohorts.tsv", COHORTS, "Trait Z a.tsv", "Trait A b.tsv");
        Path batch = run(0, "samplesize", "--cohorts", manifest, "--leave-one-out", "true");
        assertEquals(3, rows(batch, "runs.tsv").size());
        Path first = batch.resolve("analysis-1/panel-1"), second = batch.resolve("analysis-1/panel-2");
        samePool(run(0, "samplesize", "--inputs", b), first, false);
        samePool(run(0, "samplesize", "--inputs", a), second, false);
        var row = marker(first, "comparison.tsv", "gene");
        assertEquals("NA", row.get("retained_effect"));
        assertEquals("NA", row.get("delta_effect"));
        assertEquals(-1, Double.parseDouble(row.get("retained_z")), 1e-10);
        assertEquals(2, Double.parseDouble(marker(second, "comparison.tsv", "gene").get("retained_z")), 1e-10);
    }

    @Test void rejectsInvalidNamesConflictingOptionsAndInvalidPanels() throws IOException {
        String a = study("a.tsv", "x A C 1 - 100 .5 - +");
        study("b.tsv", "x A C 4 - 200 1 - +");
        for (String row : List.of(" B b.tsv", "Trait  b.tsv", "Trait A b.tsv", "Trait B a.tsv"))
            run(2, "stderr", "--cohorts", table("bad.tsv", COHORTS, "Trait A a.tsv", row));
        String manifest = table("cohorts.tsv", COHORTS, "Trait A a.tsv", "Trait B b.tsv");
        for (String row : List.of("Other West B", "Trait West C", "Trait  B", "Trait West A", "Trait West B"))
            run(2, "stderr", "--cohorts", manifest, "--exclusions",
                    table("bad.tsv", EXCLUSIONS, "Trait West A", row));
        run(2, "stderr", "--cohorts", manifest, "--inputs", a);
        run(2, "stderr", "--cohorts", manifest, "--leave-one-out", "true", "--exclusions",
                table("omit.tsv", EXCLUSIONS, "Trait West A"));
    }

    @Test void missingOrMalformedLaterStudyLeavesNoProductsFromEarlierAnalyses() throws IOException {
        study("a.tsv", "x A C 1 - 100 .5 - +");
        study("b.tsv", "x A C 4 - 200 1 - +");
        study("c.tsv", "x A C -2 - 300 1 - +");
        String manifest = table("cohorts.tsv", COHORTS, "First A a.tsv", "First B b.tsv",
                "Last A c.tsv", "Last B d.tsv");
        Path skipped = run(3, "stderr", "--cohorts", manifest, "--leave-one-out", "true");
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("d.tsv"));
        study("d.tsv", "x A C 2 - 400 0 - +");
        run(2, "stderr", "--cohorts", manifest, "--leave-one-out", "true");
    }
}
