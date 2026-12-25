/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

/** Synthetic controls with known multinomial logits and independently calculated Fisher information. */
final class StudyVgamTest {
    @TempDir Path temp;
    private static final double EPS = 2e-6;
    private static final List<String> CLASSES = List.of("negative", "middle", "positive");

    private Path run(int expected, String input, String... options) throws IOException {
        Path dir = Files.createTempDirectory(temp, "vgam-");
        Path file = dir.resolve("data.tsv"), out = dir.resolve("result");
        if (input != null) Files.writeString(file, input);
        var args = new ArrayList<>(List.of("vgam", "--input", file.toString(), "--out", out.toString(),
                "--response", "AT", "--score", "prs", "--grid", "-1,0,1"));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, StudyRegressionCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            for (String name : List.of("coefficients.tsv", "estimates.tsv", "marginal.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private static List<CSVRecord> read(Path dir, String file) throws IOException {
        try (var table = AnalysisFileSupport.open(dir.resolve(file))) {
            return table.getRecords();
        }
    }

    private static double value(CSVRecord row, String column) {
        return Double.parseDouble(row.get(column));
    }

    private static CSVRecord coefficient(List<CSVRecord> rows, String category, String term) {
        return rows.stream().filter(r -> category.equals(r.get("category")) && term.equals(r.get("term")))
                .findFirst().orElseThrow(() -> new AssertionError(category + " " + term));
    }

    private static CSVRecord marginal(List<CSVRecord> rows, int score, String category) {
        return rows.stream().filter(r -> category.equals(r.get("category")) && value(r, "score") == score)
                .findFirst().orElseThrow(() -> new AssertionError(category + " at " + score));
    }

    // Every cell has these exact counts for PRS -1 and +1. The geometric means give counts
    // proportional to the fitted class probabilities at PRS 0, holding age and sex fixed.
    private static double[] proportions(int score, int age, boolean male) {
        double middle = Math.pow(2, (score + 3) / 2.0 + age) * (male ? 3 : 1);
        double positive = Math.pow(3, score + 1 + age) * (male ? 2 : 1);
        return new double[]{8, middle, positive};
    }

    private static String population() {
        StringBuilder text = new StringBuilder("id\tAT\tprs\tage\tsex\tunused\n");
        int id = 0;
        for (String sex : List.of("M", "F")) for (int age : new int[]{0, 1}) for (int prs : new int[]{-1, 1}) {
            double[] counts = proportions(prs, age, sex.equals("M"));
            for (int k = 0; k < counts.length; k++) for (int j = 0; j < counts[k]; j++)
                text.append('s').append(++id).append('\t').append(CLASSES.get(k)).append('\t').append(prs)
                        .append('\t').append(age).append('\t').append(sex).append("\tNA\n");
        }
        assertEquals(256, id);
        return text.toString();
    }

    private Path fit(String input, String baseline) throws IOException {
        return run(0, input, "--terms", "prs,age,sex", "--factors", "sex", "--references", "sex=F",
                "--baseline", baseline, "--id", "id");
    }

    @Test void knownLogitsFactorContrastAndFisherInference() throws IOException {
        Path out = fit(population(), "negative");
        var rows = read(out, "coefficients.tsv");
        assertEquals(8, rows.size());
        // Independent covariance from the inverse of sum_i (diag(p_i) - p_i p_i') x (x_i x_i'),
        // omitting the baseline row and column in the class block.
        double[] se = {.3748197325472791, .1834242084945173, .3653496771784091, .3769649061452202,
                .3658777395334036, .2028589959972297, .3551011911044262, .3496141642768547};
        double[] beta = {Math.log(Math.sqrt(8) / 8), Math.log(2) / 2, Math.log(2), Math.log(3),
                Math.log(3.0 / 8), Math.log(3), Math.log(3), Math.log(2)};
        int i = 0;
        for (String category : List.of("middle", "positive")) {
            for (String term : List.of("(Intercept)", "prs", "age", "sexM")) {
                var row = coefficient(rows, category, term);
                assertEquals(beta[i], value(row, "estimate"), EPS);
                assertEquals(se[i], value(row, "se"), EPS);
                assertEquals(beta[i] / se[i], value(row, "z"), EPS);
                assertEquals(beta[i] - 1.95996398454 * se[i], value(row, "lower"), EPS);
                assertEquals(beta[i] + 1.95996398454 * se[i], value(row, "upper"), EPS);
                i++;
            }
        }
        assertEquals(.058829571558547795, value(coefficient(rows, "middle", "prs"), "p"), EPS);
        assertEquals(6.106819030807834e-8, value(coefficient(rows, "positive", "prs"), "p"), 1e-11);
    }

    @Test void standardizedPredictionsKeepObservedCovariatesAndOmitIncompleteRows() throws IOException {
        String valid = population();
        Path out = fit(valid + "bad1\tnegative\tNA\t1\tM\tok\nbad2\tpositive\t0\t\tF\tok\n"
                + "bad3\tmiddle\tNaN\t1\tM\tok\nbad4\tNA\t0\t0\tF\tok\n", "negative");
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        var observed = read(out, "estimates.tsv");
        assertEquals(3 * 256, observed.size());
        var individuals = valid.lines().skip(1).map(s -> s.split("\t")).toList();
        var seen = new HashSet<List<String>>();
        for (var row : observed) {
            String id = row.get("id");
            assertTrue(id.startsWith("s"), id);
            int index = Integer.parseInt(id.substring(1)) - 1;
            String[] person = individuals.get(index);
            assertEquals(person[1], row.get("observed"));
            int k = CLASSES.indexOf(row.get("category"));
            assertTrue(k >= 0 && seen.add(List.of(id, row.get("category"))));
            double[] w = proportions(Integer.parseInt(person[2]), Integer.parseInt(person[3]), person[4].equals("M"));
            assertEquals(w[k] / Arrays.stream(w).sum(), value(row, "probability"), EPS);
        }
        var margins = read(out, "marginal.tsv");
        assertEquals(9, margins.size());
        // Delta SEs from the covariance of the average gradient over all 256 complete rows.
        double[][] se = {{.05797328953596, .05767698094213, .04742481224282},
                {.03263821508462, .03532463035125, .03972599934218},
                {.02716064002743, .03155099024367, .03567004750720}};
        for (int g = -1; g <= 1; g++) {
            double[] average = new double[3];
            for (var person : individuals) {
                double[] w = proportions(g, Integer.parseInt(person[3]), person[4].equals("M"));
                double total = Arrays.stream(w).sum();
                for (int k = 0; k < 3; k++) average[k] += w[k] / total / individuals.size();
            }
            for (int k = 0; k < 3; k++) {
                var row = marginal(margins, g, CLASSES.get(k));
                double sigma = se[g + 1][k];
                assertEquals(average[k], value(row, "probability"), EPS);
                assertEquals(sigma, value(row, "se"), EPS);
                assertEquals(average[k] - 1.95996398454 * sigma, value(row, "lower"), EPS);
                assertEquals(average[k] + 1.95996398454 * sigma, value(row, "upper"), EPS);
            }
        }
    }

    @Test void changingBaselinePreservesProbabilitiesAndTransformsContrasts() throws IOException {
        Path first = fit(population(), "negative");
        Path second = fit(population(), "positive");
        var rows = read(second, "coefficients.tsv");
        assertEquals(-Math.log(3), value(coefficient(rows, "negative", "prs"), "estimate"), EPS);
        assertEquals(Math.log(2) / 2 - Math.log(3), value(coefficient(rows, "middle", "prs"), "estimate"), EPS);
        var a = read(first, "marginal.tsv");
        var b = read(second, "marginal.tsv");
        for (String c : CLASSES) for (int g = -1; g <= 1; g++)
            for (String field : List.of("probability", "se"))
                assertEquals(value(marginal(a, g, c), field), value(marginal(b, g, c), field), EPS);
    }

    @Test void fourCategoriesWithKnownGridAndClippedInterval() throws IOException {
        StringBuilder input = new StringBuilder("AT\tprs\n");
        var names = List.of("negative", "tau", "amyloid", "both");
        for (int k = 0; k < 4; k++) {
            input.append((names.get(k) + "\t-1\n").repeat(16 >> k));
            input.append((names.get(k) + "\t1\n").repeat(2 << k));
        }
        Path out = run(0, input.toString(), "--terms", "prs", "--baseline", "negative");
        var margins = read(out, "marginal.tsv");
        assertEquals(12, margins.size());
        for (int k = 0; k < 4; k++) {
            String name = names.get(k);
            assertEquals((16 >> k) / 30.0, value(marginal(margins, -1, name), "probability"), EPS);
            assertEquals(.25, value(marginal(margins, 0, name), "probability"), EPS);
            assertEquals((2 << k) / 30.0, value(marginal(margins, 1, name), "probability"), EPS);
        }
        assertEquals(0, value(marginal(margins, -1, "both"), "lower"), EPS);
        assertEquals(Math.sqrt(14.0 / 225 / 30), value(marginal(margins, -1, "both"), "se"), EPS);
    }

    @Test void missingInputAndInvalidDesignDoNotPublishPartialResults() throws IOException {
        run(3, null, "--terms", "prs", "--baseline", "negative");
        run(2, population(), "--terms", "prs", "--baseline", "absent");
        run(2, population(), "--terms", "prs,sex", "--factors", "sex", "--references", "sex=X",
                "--baseline", "negative");
        run(2, population(), "--terms", "prs,unknown", "--baseline", "negative");
        run(2, population(), "--terms", "prs");
    }
}
