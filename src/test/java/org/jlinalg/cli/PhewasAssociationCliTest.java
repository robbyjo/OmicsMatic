/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class PhewasAssociationCliTest {
    @TempDir Path dir;
    Path input, deep;
    @BeforeEach void cohort() throws IOException {
        input = dir.resolve("people.tsv");
        deep = dir.resolve("phenotypes.tsv");
        var d = new StringBuilder("eid\tx\tdup\tg\tage\ty\trare\tfixed\tz\tsep\tpartial\n");
        var t = new StringBuilder("phecode\teid\tclassification\n");
        // x=0 has 20 cases and 40 controls. x=1 has 40 cases and 20 controls.
        for (int i = 0; i < 122; i++) {
            int x = (i / 60) % 2;
            int y = i % 60 < (x == 0 ? 20 : 40) ? 1 : 0;
            String outcome = i < 120 ? String.valueOf(y) : "NA";
            d.append("s").append(i).append('\t').append(x).append('\t').append(x)
                    .append('\t').append(i % 3).append('\t').append(20 + i % 7).append('\t')
                    .append(outcome).append('\t').append(i < 19 ? 1 : 0).append("\t1\t")
                    .append(3 * x + i % 5).append('\t').append(x).append('\t')
                    .append(i == 0 || i == 120 ? "NA" : x).append('\n');
            t.insert(t.indexOf("\n") + 1, "250.2\ts" + i + "\t" + (i == 120 ? "excluded" : i == 121
                    ? "below_threshold" : y == 1 ? "case" : "control") + "\n");
        }
        Files.writeString(input, d);
        Files.writeString(deep, t);
    }

    Path run(String name, int expected, String predictor, String mode, String... options) throws IOException {
        var out = dir.resolve(name);
        var args = new ArrayList<>(List.of("associate", "--input", input.toString(), "--out", out.toString(),
                "--predictors", predictor, "--coding", mode));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, PhewasMapCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(out.resolve("associations.tsv")));
            assertFalse(Files.exists(out.resolve("models.tsv")));
        }
        return out;
    }

    @Test void knownOddsAndCaseThreshold() throws IOException {
        var out = run("odds", 0, "x", "score", "--binary", "y,rare,fixed,sep");
        var models = Files.readAllLines(out.resolve("models.tsv"));
        var hits = Files.readAllLines(out.resolve("associations.tsv"));
        assertEquals(5, models.size());
        assertEquals(2, hits.size());
        var row = hits.get(1).split("\t");
        assertEquals(Math.log(4), Double.parseDouble(row[2]), 1e-8);
        assertEquals(Math.sqrt(.15), Double.parseDouble(row[3]), 1e-5);
        assertEquals(4, Double.parseDouble(row[4]), 1e-7);
        assertEquals("120", row[7]);
        assertEquals(Double.parseDouble(row[5]), Double.parseDouble(row[17]), 1e-15);
        assertTrue(models.get(2).contains("insufficient_cases_or_controls"));
        assertTrue(models.get(3).contains("nonvarying_outcome_or_predictor"));
        assertTrue(models.get(4).contains("separation"));
    }

    @Test void deepUsesExactIdAndOmitsBothExcludedStates() throws IOException {
        var a = run("wide", 0, "x,partial", "score", "--binary", "y", "--covariates", "age");
        var b = run("long", 0, "x,partial", "score", "--deep", deep.toString(), "--covariates", "age");
        assertEquals(Files.readString(a.resolve("models.tsv")).replace("\ny\t", "\n250.2\t"),
                Files.readString(b.resolve("models.tsv")));
        var row = Files.readAllLines(b.resolve("models.tsv")).get(2).split("\t");
        assertEquals("119", row[7]);
        assertEquals("1", row[12]);
    }

    @Test void inclusiveMinimumCountPerGroup() throws IOException {
        var out = run("min", 0, "x", "score", "--binary", "y,rare", "--min-records", "60");
        assertEquals(2, Files.readAllLines(out.resolve("associations.tsv")).size());
    }

    @Test void twoTailsAndQuantitativeOutcome() throws IOException {
        var out = run("g", 0, "g", "genotype", "--binary", "y", "--quantitative", "z");
        var models = Files.readAllLines(out.resolve("models.tsv"));
        var row = models.get(1).split("\t");
        assertEquals(1, Double.parseDouble(row[10]) + Double.parseDouble(row[18]), 1e-14);
        assertTrue(Double.parseDouble(row[10]) > .999);
        assertEquals(.5, Double.parseDouble(row[11]));
        assertTrue(models.get(2).contains("\tlinear\t122\tNA\tNA"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("HWE_upper"));
    }

    @Test void singularDesignCannotChangeTargetCoefficient() throws IOException {
        var out = run("rank", 0, "x,g", "score", "--binary", "y", "--covariates", "dup");
        assertTrue(Files.readString(out.resolve("models.tsv")).contains("rank_deficient_design"));
        assertEquals(2, Files.readAllLines(out.resolve("associations.tsv")).size());
    }

    @Test void allModelsOmitted() throws IOException { run("none", 2, "x", "score", "--binary", "rare,fixed"); }
    @Test void missingInput() throws IOException { Files.delete(input); run("missing", 3, "g", "score", "--binary", "y"); }
    @Test void invalidCall() throws IOException { run("alleles", 2, "age", "genotype", "--binary", "y"); }
    @Test void invalidBinary() throws IOException { run("coding", 2, "x", "score", "--binary", "g"); }
    @Test void repeatedRole() throws IOException { run("roles", 2, "x", "score", "--binary", "x"); }
    @Test void duplicateEid() throws IOException {
        Files.writeString(input, Files.readAllLines(input).get(1) + "\n", StandardOpenOption.APPEND);
        run("duplicate", 2, "x", "score", "--binary", "y");
    }
    @ParameterizedTest @ValueSource(strings={"unknown", "duplicate", "incomplete", "invalid"})
    void malformedClassifications(String action) throws IOException {
        String s = Files.readString(deep);
        Files.writeString(deep, switch (action) {
            case "unknown" -> s.replace("\ts1\t", "\tsOther\t");
            case "duplicate" -> s.replace("\ts1\t", "\ts2\t");
            case "incomplete" -> s.substring(0, s.lastIndexOf('\n', s.length() - 2) + 1);
            default -> s.replace("below_threshold", "unsure");
        });
        run(action, 2, "x", "score", "--deep", deep.toString());
    }
}
