/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class RStatsFactorTest {
    @TempDir Path temp;
    private static final double[] LOAD = {.8, .7, .6, .75, .65, .55};

    // Three indicators per factor, with correlation .38 between the two latent factors.
    private static double correlation(int i, int j) {
        return i == j ? 1 : LOAD[i] * LOAD[j] * (i / 3 == j / 3 ? 1 : .38);
    }

    private static String matrix(boolean two, boolean scaled) {
        var text = new StringBuilder("trait\tA\tB\tC\tD\tE\tF\n");
        for (int i = 0; i < 6; i++) {
            text.append((char) ('A' + i));
            for (int j = 0; j < 6; j++) {
                double r = two ? correlation(i, j) : (i == j ? 1 : .36);
                text.append('\t').append(scaled ? Math.scalb(r, i + j - 4) : r);
            }
            text.append('\n');
        }
        return text.toString();
    }

    private Path run(int expected, String data, String factors, String rotation, String... extra)
            throws IOException {
        Path root = Files.createTempDirectory(temp, "case-");
        Path input = root.resolve("in.tsv"), out = root.resolve("results");
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("factor", "--input", input.toString(), "--factors", factors,
                "--out", out.toString()));
        if (rotation != null) args.addAll(List.of("--rotation", rotation));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, RStatsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            for (String name : List.of("models.tsv", "kmo.tsv", "factor-1", "factor-2"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private static List<CSVRecord> read(Path out, String file) throws IOException {
        try (var table = PhmTables.open(out.resolve(file))) {
            return table.getRecords();
        }
    }

    private static double value(CSVRecord row, String name) {
        return Double.parseDouble(row.get(name));
    }

    @Test void exactOneFactorAndKmoWithoutInventingSampleSize() throws IOException {
        Path out = run(0, matrix(false, false), "1", "none");
        var model = read(out, "models.tsv").get(0);
        assertEquals(9, value(model, "df"));
        assertEquals(0, value(model, "objective"), 1e-8);
        assertEquals("NA", model.get("statistic"));
        assertEquals("NA", model.get("p"));

        // For compound symmetry, each partial correlation is r / (1 + (p - 2)r).
        double ratio = 1 + 4 * .36;
        var kmo = read(out, "kmo.tsv");
        assertEquals(7, kmo.size());
        for (var row : kmo) assertEquals(ratio * ratio / (1 + ratio * ratio), value(row, "msa"), 1e-10);
        var loadings = read(out, "factor-1/loadings.tsv");
        assertEquals(6, loadings.size());
        for (var row : loadings) {
            assertEquals(.6, Math.abs(value(row, "Factor1")), 1e-4);
            assertEquals(.64, value(row, "uniqueness"), 1e-4);
            assertEquals(.36, value(row, "communality"), 1e-4);
        }
        var variance = read(out, "factor-1/variance.tsv").get(0);
        assertEquals(2.16, value(variance, "ss"), 6e-4);
        assertEquals(.36, value(variance, "proportion"), 1e-4);
        assertEquals(.36, value(variance, "cumulative"), 1e-4);
    }

    @Test void ldscIdAndTraitHeadersProduceIdenticalFitsWithoutSampleSize() throws IOException {
        for (boolean covariance : List.of(false, true)) {
            String data = matrix(true, covariance);
            Path legacy = run(0, data, "2", "promax");
            Path ldsc = run(0, data.replaceFirst("^trait", "id"), "2", "promax");
            for (String file : List.of("kmo.tsv", "models.tsv", "factor-2/loadings.tsv", "factor-2/phi.tsv",
                    "factor-2/variance.tsv", "factor-2/residuals.tsv", "WARNINGS.md"))
                assertEquals(-1L, Files.mismatch(legacy.resolve(file), ldsc.resolve(file)), file);
            var model = read(ldsc, "models.tsv").get(0);
            assertEquals("NA", model.get("statistic"));
            assertEquals("NA", model.get("p"));
        }
    }

    @Test void rejectsPaddedMismatchedAndReservedLabelsOnBothAxes() throws IOException {
        String valid = matrix(false, false);
        for (String axis : List.of("trait", "id")) {
            String data = valid.replaceFirst("^trait", axis);
            for (String invalid : List.of(" " + data, data.replaceFirst("^" + axis, axis + " "),
                    data.replace("\tA\t", "\t A\t"), data.replace("\nB\t", "\nB \t"),
                    data.replace("C\t", " C\t"), data.replace("D\t", "overall\t"),
                    data.replace("E\t", axis + "\t"), data.replace("\nF\t", "\nA\t")))
                run(2, invalid, "1", "none");
        }
        run(2, valid.replaceFirst("^trait", "pair"), "1", "none");
    }

    @Test void obliqueAndOrthogonalRotationsRecoverTheSameStandardizedCovariance() throws IOException {
        for (String rotation : List.of("promax", "varimax")) {
            Path out = run(0, matrix(true, rotation.equals("promax")), "1,2", rotation,
                    "--observations", "300", "--lower", ".005");
            var models = read(out, "models.tsv");
            assertEquals(2, models.size());
            var one = models.get(0);
            var two = models.get(1);
            assertEquals(1, value(one, "factors"));
            assertEquals(2, value(two, "factors"));
            assertEquals(4, value(two, "df"));
            assertTrue(value(one, "objective") > .01);
            assertEquals(295.5 * value(one, "objective"), value(one, "statistic"), 1e-6);
            assertTrue(value(one, "p") < .001);
            assertEquals(0, value(two, "objective"), 1e-7);
            assertTrue(value(two, "p") > .999);

            var phi = read(out, "factor-2/phi.tsv");
            assertEquals(2, phi.size());
            double r = value(phi.get(0), "Factor2");
            assertEquals(r, value(phi.get(1), "Factor1"), 1e-9);
            assertEquals(1, value(phi.get(0), "Factor1"), 1e-9);
            assertEquals(1, value(phi.get(1), "Factor2"), 1e-9);
            if (rotation.equals("promax")) assertTrue(Math.abs(r) > .1);
            else assertEquals(0, r, 1e-9);

            // Compare L Phi L' directly so both sign and factor permutations are immaterial.
            var rows = read(out, "factor-2/loadings.tsv");
            assertEquals(6, rows.size());
            for (int i = 0; i < rows.size(); i++) {
                var a = rows.get(i);
                assertEquals(String.valueOf((char) ('A' + i)), a.get("trait"));
                double u = value(a, "uniqueness");
                assertEquals(1 - LOAD[i] * LOAD[i], u, 5e-4);
                for (int j = 0; j < rows.size(); j++) {
                    var b = rows.get(j);
                    double projected = (value(a, "Factor1") + r * value(a, "Factor2")) * value(b, "Factor1")
                            + (value(a, "Factor2") + r * value(a, "Factor1")) * value(b, "Factor2");
                    if (i == j) assertEquals(projected, value(a, "communality"), 1e-8);
                    assertEquals(correlation(i, j), projected + (i == j ? u : 0), 5e-4, rotation);
                }
            }
        }
    }

    @Test void rejectsInvalidAxesNonfiniteAndNonpositiveDefiniteMatrices() throws IOException {
        String valid = matrix(false, false);
        for (String data : List.of(valid.replace("A\tB\tC", "A\tA\tC"),
                valid.replace("A\tB\tC", "B\tA\tC"),
                valid.replaceFirst("0[.]36", "NaN"), valid.replaceFirst("0[.]36", "0.32"),
                valid.replaceFirst("1[.]0", "0.0"), valid.replace("0.36", "1.0"),
                valid.replace("0.36", "-0.4"), "trait\tA\tB\nA\t1\t.5\nB\t.5\t1\n"))
            run(2, data, "1", "none");
    }

    @Test void invalidModelsFailWithoutPublishingAnySuccessfulSubset() throws IOException {
        String data = matrix(true, false);
        for (String k : List.of("0", "-1", "1,4", "2.5"))
            run(2, data, k, "varimax");
        run(2, data, "1", null);
        run(2, data, "2", "unknown");
        run(2, data, "2", "none", "--observations", "6");
        run(2, data, "2", "none", "--lower", "-0.01");
    }

    @Test void missingMatrixIsAnActionableSkip() throws IOException {
        Path out = run(3, null, "1", "none");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
    }
}
