/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class EggerSimexTest {
    @TempDir Path root;
    private int trial;
    private static final String HEADER =
            "variant_id\tbeta_exposure\tse_exposure\tbeta_outcome\tse_outcome\n";
    private static final List<String> TABLES = List.of("diagnostics.tsv", "results.tsv", "path.tsv");

    private Path run(int expected, String... options) throws IOException {
        Path out = root.resolve("result " + ++trial);
        var args = new ArrayList<>(List.of("mendelian-randomization", "egger-simex",
                "--input", root.resolve("stats.tsv").toString(), "--out", out.toString(),
                "--no-config"));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), stream, stream),
                    () -> args + "\n" + log.toString(UTF_8));
        }
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        assertFalse(Files.exists(out.resolve("work")));
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log::toString);
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(code), warnings);
            for (String table : TABLES) assertFalse(Files.exists(out.resolve(table)), table);
        }
        return out;
    }

    // Unit exposure errors. X is symmetric about 8, so Q_GX = 2(d^2 + 1), df = 4.
    // The residuals are orthogonal to both columns of the unperturbed design.
    private void panel(int d, boolean flip) throws IOException {
        int[] x = {8 - d, 7, 8, 9, 8 + d};
        int[] residual = {8, -8, 0, -8, 8};
        var text = new StringBuilder(HEADER);
        for (int i = 0; i < x.length; i++) {
            int sign = flip && (i == 0 || i == 3) ? -1 : 1;
            int y = 1 + 2 * x[i] + residual[i];
            text.append("v").append(i).append('\t').append(sign * x[i]).append("\t1\t")
                    .append(sign * y).append("\t1\n");
        }
        Files.writeString(root.resolve("stats.tsv"), text);
    }

    private static List<Map<String, String>> read(Path output, String table) throws IOException {
        var lines = Files.readAllLines(output.resolve(table));
        String[] header = lines.get(0).split("\t", -1);
        var rows = new ArrayList<Map<String, String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(header.length, fields.length, line);
            var row = new LinkedHashMap<String, String>();
            for (int i = 0; i < header.length; i++) assertNull(row.put(header[i], fields[i]));
            rows.add(row);
        }
        return rows;
    }

    private static double number(Map<String, String> row, String column) {
        assertTrue(row.containsKey(column), column);
        return Double.parseDouble(row.get(column));
    }

    private static Map<String, String> decision(Path dir, String expected) throws IOException {
        var rows = read(dir, "diagnostics.tsv");
        assertEquals(1, rows.size());
        var row = rows.get(0);
        assertEquals(5, number(row, "n"));
        assertEquals(expected, row.get("decision"));
        return row;
    }

    private static Map<String, String> term(Path dir, String label) throws IOException {
        var rows = read(dir, "results.tsv");
        assertEquals(2, rows.size());
        var row = rows.stream().filter(r -> label.equals(r.get("term"))).findFirst().orElseThrow();
        double p = number(row, "p_value");
        assertTrue(p >= 0 && p <= 1);
        double se = number(row, "se");
        assertTrue(se > 0 && Double.isFinite(se));
        return row;
    }

    private static void path(Path dir, double... expected) throws IOException {
        var rows = read(dir, "path.tsv");
        assertEquals(expected.length, rows.size());
        for (int i = 0; i < expected.length; i++)
            assertEquals(expected[i], number(rows.get(i), "lambda"), 1e-14);
    }

    @Test
    void bothP125BoundariesSelectSimex() throws IOException {
        for (int d : new int[] {2, 3}) {
            panel(d, false);
            Path dir = run(0, "--policy", "p125", "--i2", "gx");
            var diagnostics = decision(dir, "SIMEX");
            assertEquals(d == 2 ? 10 : 20, number(diagnostics, "q_gx"), 1e-12);
            assertEquals(d == 2 ? .6 : .8, number(diagnostics, "i2_gx"), 1e-14);
            path(dir, 0, .5, 1, 1.5, 2);
            term(dir, "intercept");
            term(dir, "slope");
        }
    }

    @Test
    void weakPanelReportsSuppressionWithoutRegressionTables() throws IOException {
        panel(1, false);
        Path dir = run(0, "--policy", "p125", "--i2", "gx");
        var diagnostics = decision(dir, "SUPPRESS");
        assertEquals(4, number(diagnostics, "q_gx"), 1e-12);
        assertEquals(0, number(diagnostics, "i2_gx"), 1e-14);
        assertFalse(Files.readString(dir.resolve("WARNINGS.md")).isBlank());
        assertFalse(Files.exists(dir.resolve("results.tsv")));
        assertFalse(Files.exists(dir.resolve("path.tsv")));
    }

    @Test
    void strongPanelKeepsNaiveSlopeAndIntercept() throws IOException {
        panel(4, true);
        Path dir = run(0, "--policy", "p125", "--i2", "gx");
        var diagnostics = decision(dir, "NAIVE");
        assertEquals(34, number(diagnostics, "q_gx"), 1e-12);
        assertEquals(30.0 / 34, number(diagnostics, "i2_gx"), 1e-14);
        var slope = term(dir, "slope");
        assertEquals(2, number(slope, "estimate"), 1e-12);
        assertEquals(Math.sqrt(256.0 / (3 * 34)), number(slope, "se"), 1e-12);
        assertEquals(1, number(term(dir, "intercept"), "estimate"), 1e-12);
    }

    @Test
    void unequalOutcomeErrorsCanChangeTheP125Decision() throws IOException {
        // X.X = 354, X.Sy = 342, Sy.Sy = 331. The weighted Q is 354 - 342^2/331.
        Files.writeString(root.resolve("stats.tsv"), HEADER
                + "a\t4\t1\t17\t4\nb\t7\t1\t7\t7\nc\t8\t1\t17\t8\n"
                + "d\t9\t1\t11\t9\ne\t12\t1\t33\t11\n");
        var gx = decision(run(0, "--policy", "p125", "--i2", "gx"), "NAIVE");
        var w = decision(run(0, "--policy", "p125", "--i2", "weighted"), "SUPPRESS");
        for (var row : List.of(gx, w)) {
            assertEquals(34, number(row, "q_gx"), 1e-12);
            assertEquals(210.0 / 331, number(row, "q_weighted"), 1e-12);
            assertEquals(0, number(row, "i2_weighted"), 1e-14);
        }
    }

    @Test
    void quadraticExtrapolationMatchesIndependentRControl() throws IOException {
        panel(4, false);
        Path dir = run(0, "--seed", "1", "--simulations", "100");
        decision(dir, "SIMEX");
        path(dir, 0, .5, 1, 1.5, 2);
        // R 4.6.1 set.seed(1), lm(y ~ xx) for xx = x + sqrt(lambda) * rnorm(5).
        // Include the unperturbed fit at zero. Predict each mean coefficient at -1
        // with lm(meanCoefficient ~ lambda + I(lambda^2)).
        assertEquals(-0.73071291086345669, number(term(dir, "intercept"), "estimate"), 1e-10);
        assertEquals(2.21838437219767526, number(term(dir, "slope"), "estimate"), 1e-10);
    }

    @Test
    void seededSimulationIsReproducibleAndInvariantToJointAlleleFlips() throws IOException {
        panel(4, false);
        Path first = run(0, "--seed", "1");
        Path repeat = run(0, "--seed", "1");
        panel(4, true);
        Path flipped = run(0, "--seed", "1");
        for (String table : TABLES)
            assertEquals(-1L, Files.mismatch(first.resolve(table), repeat.resolve(table)), table);
        for (String table : List.of("results.tsv", "path.tsv"))
            assertEquals(-1L, Files.mismatch(first.resolve(table), flipped.resolve(table)), table);
        assertNotEquals(Files.readString(first.resolve("path.tsv")),
                Files.readString(run(0, "--seed", "37").resolve("path.tsv")));
    }

    @Test
    void customLevelsAndLinearExtrapolationUseTheRequestedPath() throws IOException {
        panel(4, false);
        Path dir = run(0, "--seed", "23", "--simulations", "75", "--lambda", "0.25,0.75,1.25",
                "--fit", "linear", "--variance-fit", "linear");
        path(dir, 0, .25, .75, 1.25);
        term(dir, "intercept");
        term(dir, "slope");
    }

    @Test
    void invalidPoliciesAndSimulationSettingsFailWithoutPublishingTables() throws IOException {
        panel(4, false);
        run(2, "--policy", "p125");
        run(2, "--policy", "automatic");
        run(2, "--i2", "unknown");
        run(2, "--fit", "cubic");
        run(2, "--variance-fit", "cubic");
        run(2, "--lambda", "-1,1,2");
        run(2, "--lambda", "0.5,NaN,2");
        run(2, "--simulations", "0");
    }

    @Test
    void distinguishMissingFileFromMalformedOrDuplicatedAssociations() throws IOException {
        run(3);
        Files.writeString(root.resolve("stats.tsv"), HEADER
                + "a\t1\t1\t1\t1\nb\t2\t0\t5\t1\nc\t3\t1\t6\t1\n");
        run(2);
        Files.writeString(root.resolve("stats.tsv"), HEADER
                + "a\t1\t1\t1\t1\nb\t2\t1\t5\t1\na\t3\t1\t6\t1\n");
        run(2);
    }
}
