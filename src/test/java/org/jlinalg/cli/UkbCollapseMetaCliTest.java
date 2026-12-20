/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class UkbCollapseMetaCliTest {
    private static final String KEYS = "trait\tgene\tmask\tancestry\t";
    private static final String BINARY = KEYS + "case_carriers\tcase_noncarriers\tcontrol_carriers\tcontrol_noncarriers\n";
    private static final String QUANTITATIVE = KEYS + "beta\tse\n";
    private static final String ENG = "T1\tENG\tptv5pcnt\tEUR\t4\t123\t23\t437662\n";
    @TempDir Path dir;
    private int attempt;

    private Path run(String operation, String contents, int code, String status) throws IOException {
        Path input = dir.resolve("input-" + ++attempt + ".tsv");
        Path out = dir.resolve("out-" + attempt);
        if (contents != null) Files.writeString(input, contents);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int actual = UkbCollapseMetaCli.run(new String[]{operation, "--input", input.toString(),
                    "--out", out.toString()}, stream, stream);
            assertEquals(code, actual, log.toString(StandardCharsets.UTF_8));
        }
        String analysis = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(analysis.contains("\"" + status + "\""), analysis);
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        if (code != 0) {
            assertFalse(Files.exists(out.resolve("pooled.tsv")));
            assertFalse(Files.exists(out.resolve("decisions.tsv")));
            assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        } else {
            assertTrue(Files.isRegularFile(out.resolve("decisions.tsv")));
        }
        return out;
    }

    private static List<Map<String,String>> pooled(Path out) throws IOException {
        var lines = Files.readAllLines(out.resolve("pooled.tsv"));
        var fields = lines.get(0).split("\t", -1);
        var rows = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            var values = line.split("\t", -1);
            assertEquals(fields.length, values.length);
            var row = new HashMap<String,String>();
            for (int i = 0; i < fields.length; i++) assertNull(row.put(fields[i], values[i]));
            rows.add(row);
        }
        return rows;
    }

    private static void number(Map<String,String> row, String field, double expected, double tolerance) {
        assertNotNull(row.get(field), field);
        assertEquals(expected, Double.parseDouble(row.get(field)), tolerance, field);
    }

    @Test void publishedHbbWangRowUsesConditionalInferenceAndRetainsBothApproximations() throws IOException {
        String key = "T1\tHBB\tWANG\t";
        Path out = run("binary", BINARY + key + "EUR\t30\t73\t17\t269050\n"
                + key + "EAS\t0\t66\t2\t4675\n" + key + "AFR\t33\t83\t10\t4436\n"
                + key + "SAS\t1\t22\t7\t1445\n", 0, "completed");
        var rows = pooled(out);
        assertEquals(1, rows.size());
        var row = rows.get(0);
        assertEquals("EXACT_CMH", row.get("method"));
        assertEquals("HBB", row.get("gene"));
        assertEquals("4", row.get("eligible"));
        assertEquals("4", row.get("informative"));
        double p = 3.48142571312409e-118;
        number(row, "p", p, p * 1e-9);
        number(row, "log10_p", Math.log10(p), 1e-8);
        number(row, "estimate", 1186.28119960853, 1186.28119960853 * 0.001);
        number(row, "lower", 656.422534182756, 656.422534182756 * 0.001);
        number(row, "upper", 2451.14489458389, 2451.14489458389 * 0.001);
        number(row, "asymptotic_statistic", 3217.1220273729305, 1e-8);
        number(row, "asymptotic_or", 197.79710080224382, 1e-9);
        number(row, "corrected_statistic", 3166.0461066921507, 1e-8);
        number(row, "asymptotic_p", 0, 0);
        number(row, "corrected_p", 0, 0);
        assertEquals(5, Files.readAllLines(out.resolve("decisions.tsv")).size());
    }

    @Test void eligibilityIsAppliedPerStratumBeforeChoosingFisher() throws IOException {
        Path out = run("binary", BINARY + ENG
                + "T1\tENG\tptv5pcnt\tAFR\t4\t0\t1\t90\n"
                + "T1\tENG\tptv5pcnt\tSAS\t1\t9\t0\t0\n"
                + "T2\tENG\tptv5pcnt\tEUR\t1\t4\t2\t10\n", 0, "completed");
        var rows = pooled(out);
        assertEquals(2, rows.size());
        for (var row : rows) {
            assertEquals("FISHER", row.get("method"));
            assertEquals("1", row.get("eligible"));
            assertEquals("1", row.get("informative"));
        }
        assertEquals("T1", rows.get(0).get("trait"));
        assertEquals("T2", rows.get(1).get("trait"));
        number(rows.get(0), "estimate", 618.8222, 0.00005);
        number(rows.get(0), "p", 1.1786728712884886e-10, 1e-18);
        var decisions = Files.readAllLines(out.resolve("decisions.tsv"));
        assertEquals(5, decisions.size());
        assertTrue(decisions.stream().anyMatch(s -> s.contains("AFR")));
        assertTrue(decisions.stream().anyMatch(s -> s.contains("SAS")));
    }

    @Test void emptyEligibilityAndFixedMarginsRemainAuditableNoResults() throws IOException {
        Path out = run("binary", BINARY + "T1\tG\tM\tEUR\t1\t3\t0\t25\n"
                + "T2\tG\tM\tEUR\t0\t10\t0\t25\nT2\tG\tM\tAFR\t0\t9\t0\t15\n", 0, "NO_RESULT");
        var rows = pooled(out);
        assertEquals(2, rows.size());
        assertEquals("0", rows.get(0).get("eligible"));
        assertEquals("2", rows.get(1).get("eligible"));
        for (var row : rows) {
            assertEquals("0", row.get("informative"));
            assertEquals("NO_RESULT", row.get("status"));
            assertEquals("NA", row.get("p"));
            assertEquals("NA", row.get("estimate"));
        }
        assertEquals(4, Files.readAllLines(out.resolve("decisions.tsv")).size());
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void distinctMasksProduceSingleAndPooledQuantitativeEstimates() throws IOException {
        Path out = run("quantitative", QUANTITATIVE + "T\tG\tA\tEUR\t-0.5\t0.25\n"
                + "T\tG\tB\tEUR\t0.2\t0.1\nT\tG\tB\tAFR\t0.5\t0.2\n"
                + "T\tG\tB\tEAS\t0.1\t0.15\nT\tG\tB\tSAS\t0.7\t0.25\n", 0, "completed");
        var rows = pooled(out);
        assertEquals(2, rows.size());
        var single = rows.get(0);
        assertEquals("A", single.get("mask"));
        assertEquals("WALD", single.get("method"));
        number(single, "statistic", -2, 0);
        number(single, "p", 0.0455002638963584, 1e-13);
        assertEquals("NA", single.get("q"));
        var pooled = rows.get(1);
        assertEquals("B", pooled.get("mask"));
        assertEquals("IVW", pooled.get("method"));
        number(pooled, "estimate", 0.25961653684841224, 1e-13);
        number(pooled, "se", 0.07343330694720969, 1e-13);
        number(pooled, "q", 6.035350509286997, 1e-13);
        number(pooled, "q_p", 0.10990295531017163, 1e-13);
        number(pooled, "i_squared", 0.5029286210662165, 1e-13);
    }

    @Test void duplicateAncestryOrDecreasingKeysFailWithoutPartialTables() throws IOException {
        run("binary", BINARY + ENG + ENG, 2, "failed");
        String first = "A\tG\tM\tEUR\t1\t1\n";
        for (String late : List.of("A\tG\tM\tAFR\t1\t1\n", "B\tF\tM\tEUR\t1\t1\n", "B\tG\tL\tEUR\t1\t1\n")) {
            run("quantitative", QUANTITATIVE + first + "B\tG\tM\tEUR\t1\t1\n" + late, 2, "failed");
        }
    }

    @Test void invalidCountsEstimatesOrHeaderAreFailures() throws IOException {
        run("binary", BINARY + ENG + "T2\tG\tM\tEUR\t-1\t10\t5\t5\n", 2, "failed");
        run("binary", BINARY + "T\tG\tM\tEUR\t0.5\t5\t1\t8\n", 2, "failed");
        run("quantitative", QUANTITATIVE + "T\tG\tM\tEUR\tNaN\t0.1\n", 2, "failed");
        run("quantitative", QUANTITATIVE + "T\tG\tM\tEUR\t1\t0\n", 2, "failed");
        run("quantitative", BINARY + ENG, 2, "failed");
    }

    @Test void missingInputIsSkippedWithInstructions() throws IOException {
        run("binary", null, 3, "skipped");
    }
}
