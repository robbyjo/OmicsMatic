/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class SusieRssFitTest {
    private static final String STATS = "variant_id\tz\nrs9\t8\nrs2\t-0.8\n";
    private static final String LD = "variant_id\trs9\trs2\nrs9\t1\t-0.1\nrs2\t-0.1\t1\n";
    private static final String TIED = "variant_id\tz\tprior_weight\nrs9\t4\t1\nrs2\t4\t3\n";
    private static final String CORRELATED = "variant_id\trs9\trs2\nrs9\t1\t0.8\nrs2\t0.8\t1\n";
    private static final List<String> RESULTS = List.of("pip.tsv", "effects.tsv", "posterior.tsv",
            "elbo.tsv", "sets.tsv", "members.tsv");

    @TempDir Path dir;

    private Path fit(String name, int expected, String stats, String ld, String... flags) throws IOException {
        Path matrix = dir.resolve(name + "-ld.tsv");
        if (ld != null) Files.writeString(matrix, ld);
        return invoke(name, expected, stats, matrix, "500", flags);
    }

    private Path invoke(String name, int expected, String stats, Path matrix, String n, String... flags)
            throws IOException {
        Path input = dir.resolve(name + "-variants.tsv");
        if (stats != null) Files.writeString(input, stats);
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--variants", input.toString(), "--ld", matrix.toString(),
                "--sample-size", n, "--out", out.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, SusieRssFit.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(StandardCharsets.UTF_8));
        }
        assertFalse(Files.exists(out.resolve("work")));
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(marker));
            for (String filename : RESULTS) assertFalse(Files.exists(out.resolve(filename)), filename);
            // Argument parsing can fail before opening a transaction.
            if (!Files.exists(out) && expected == 2) return out;
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
        } else {
            for (String filename : RESULTS) assertTrue(Files.isRegularFile(out.resolve(filename)), filename);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        return out;
    }

    private static List<String[]> rows(Path out, String name, String header) throws IOException {
        var lines = Files.readAllLines(out.resolve(name + ".tsv"));
        assertEquals(header, lines.get(0), name);
        int width = header.split("\t").length;
        var data = new ArrayList<String[]>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(width, fields.length, name);
            data.add(fields);
        }
        return data;
    }

    private static List<String[]> pip(Path out) throws IOException {
        return rows(out, "pip", "variant_id\tpip\tposterior_mean");
    }

    private static List<String[]> sets(Path out) throws IOException {
        return rows(out, "sets", "set\teffect\tcoverage\tmin_abs_corr\tmean_abs_corr\tmedian_abs_corr\tmember_mass");
    }

    private static List<String[]> members(Path out) throws IOException {
        return rows(out, "members", "set\teffect\tvariant_id");
    }

    private static double num(String[] row, int field) {
        double value = Double.parseDouble(row[field]);
        assertTrue(Double.isFinite(value));
        return value;
    }

    private static void sameTables(Path first, Path second) throws IOException {
        for (String file : RESULTS) assertEquals(-1L, Files.mismatch(first.resolve(file), second.resolve(file)), file);
    }

    @Test void defaultFitReportsStrongSignalInSummaryOrder() throws IOException {
        Path out = fit("default", 0, STATS, LD);
        var estimates = pip(out);
        assertEquals(List.of("rs9", "rs2"), estimates.stream().map(row -> row[0]).toList());
        assertTrue(num(estimates.get(0), 1) > .999);
        assertTrue(num(estimates.get(0), 2) > 0);
        assertTrue(num(estimates.get(1), 1) < .001);
        var effects = rows(out, "effects", "effect\tV\tlbf");
        assertEquals(2, effects.size());
        assertEquals("1", effects.get(0)[0]);
        assertTrue(num(effects.get(0), 1) > 0);
        assertEquals("2", effects.get(1)[0]);
        assertTrue(num(effects.get(1), 1) <= 1e-9);
        var iterations = rows(out, "elbo", "iteration\telbo");
        assertTrue(iterations.size() >= 2);
        for (int i = 0; i < iterations.size(); i++) {
            assertEquals(i + 1, Integer.parseInt(iterations.get(i)[0]));
            num(iterations.get(i), 1);
        }
        assertEquals(1, sets(out).size());
        var selected = members(out);
        assertEquals(1, selected.size());
        assertArrayEquals(new String[]{"1", "1", "rs9"}, selected.get(0));
    }

    @Test void optimizedNullDoesNotTurnInactiveEffectsIntoSignals() throws IOException {
        Path out = fit("null", 0, "variant_id\tz\nrs9\t.25\nrs2\t-.25\n", LD);
        assertTrue(sets(out).isEmpty());
        assertTrue(members(out).isEmpty());
        var estimates = pip(out);
        assertEquals(2, estimates.size());
        for (var row : estimates) {
            assertEquals(0, num(row, 1), 1e-15);
            assertEquals(0, num(row, 2), 1e-15);
        }
    }

    @Test void fixedVarianceRespectsRelativePriorAndReportsConditionalMoments() throws IOException {
        Path out = fit("fixed", 0, TIED, CORRELATED, "--effects", "1", "--estimate-prior", "fixed",
                "--prior-variance", "0.1");
        var effects = rows(out, "effects", "effect\tV\tlbf");
        assertEquals(1, effects.size());
        assertEquals(.1, num(effects.get(0), 1), 1e-15);
        var posterior = rows(out, "posterior", "effect\tvariant_id\talpha\tmu\tmu2\tlbf_variable");
        var estimates = pip(out);
        assertEquals(2, posterior.size());
        // Equal z gives equal likelihood. susieR adds sqrt(machine epsilon) to normalized priors.
        double floor = Math.sqrt(Math.ulp(1.0));
        double variance = 1.0 / (10 + 499);
        double mu = variance * 499 * 4 / Math.sqrt(4 * 4 + 498);
        for (int i = 0; i < 2; i++) {
            String[] row = posterior.get(i);
            double alpha = ((i == 0 ? .25 : .75) + floor) / (1 + 2 * floor);
            assertEquals("1", row[0]);
            assertEquals(estimates.get(i)[0], row[1]);
            assertEquals(alpha, num(row, 2), 1e-13);
            assertEquals(mu, num(row, 3), 1e-13);
            assertEquals(variance + mu * mu, num(row, 4), 1e-13);
            assertEquals(alpha, num(estimates.get(i), 1), 1e-13);
            assertEquals(alpha * mu, num(estimates.get(i), 2), 1e-13);
        }
        assertEquals(num(posterior.get(0), 5), num(posterior.get(1), 5), 1e-13);
        var sets = sets(out);
        assertEquals(1, sets.size());
        String[] selected = sets.get(0);
        assertEquals("1", selected[0]);
        assertEquals("1", selected[1]);
        for (int i = 3; i <= 5; i++) assertEquals(.8, num(selected, i), 1e-13);
        assertEquals(1, num(selected, 6), 1e-13);
        var members = members(out);
        assertEquals(2, members.size());
        assertEquals(Set.of("rs9", "rs2"), Set.of(members.get(0)[2], members.get(1)[2]));
    }

    @Test void purityFiltersSetsButNotVariantProbabilities() throws IOException {
        Path loose = fit("loose", 0, TIED, CORRELATED, "--effects", "1", "--coverage", ".9");
        Path strict = fit("strict", 0, TIED, CORRELATED, "--effects", "1", "--coverage", ".9",
                "--min-abs-corr", ".85");
        assertEquals(2, members(loose).size());
        assertTrue(sets(strict).isEmpty());
        assertTrue(members(strict).isEmpty());
        assertEquals(-1L, Files.mismatch(loose.resolve("pip.tsv"), strict.resolve("pip.tsv")));
    }

    @Test void explicitMissingZeroAndBetaOverSeUseSameFit() throws IOException {
        Path missing = fit("missing", 0, "variant_id\tz\nrs9\t8\nrs2\tNA\n", LD, "--missing-z", "zero");
        Path beta = fit("beta", 0, "variant_id\tbeta\tstandard_error\nrs9\t2\t.25\nrs2\t0\t1\n", LD);
        assertTrue(Files.size(missing.resolve("WARNINGS.md")) > 0);
        sameTables(missing, beta);
    }

    @Test void orderedBinaryPlinkInputMatchesText() throws IOException {
        Path matrix = dir.resolve("signed.unphased.vcor1.bin");
        var buffer = ByteBuffer.allocate(4 * Double.BYTES).order(ByteOrder.LITTLE_ENDIAN);
        for (double x : new double[]{1, -.1, -.1, 1}) buffer.putDouble(x);
        Files.write(matrix, buffer.array());
        Path names = Path.of(matrix + ".vars");
        Files.writeString(names, "rs9\nrs2\n");
        Path binary = invoke("binary", 0, STATS, matrix, "500", "--ld-format", "plink2");
        sameTables(binary, fit("text", 0, STATS, LD));
        Files.writeString(names, "rs2\nrs9\n");
        invoke("swapped", 2, STATS, matrix, "500", "--ld-format", "plink2");
    }

    @Test void skipMissingInputs() throws IOException {
        fit("no-stats", 3, null, LD);
        fit("no-panel", 3, STATS, null);
    }

    @Test void nonconvergenceDoesNotPublishPartialEstimates() throws IOException {
        Path out = fit("limit", 2, STATS, LD, "--max-iterations", "1");
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
    }

    @Test void indefiniteSignedCorrelationMatrixFails() throws IOException {
        String stats = STATS + "rs3\t.5\n";
        String matrix = "variant_id\trs9\trs2\trs3\nrs9\t1\t-.9\t-.9\nrs2\t-.9\t1\t-.9\nrs3\t-.9\t-.9\t1\n";
        Path out = fit("indefinite", 2, stats, matrix);
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"variant_id\tz\nrs9\tNA\nrs2\t0\n",
            "variant_id\tz\nrs9\t8\nrs9\t-0.8\n",
            "variant_id\tz\tprior_weight\nrs9\t8\t0\nrs2\t-0.8\t0\n",
            "variant_id\tz\tprior_weight\nrs9\t8\t1\nrs2\t-0.8\t-1\n",
            "variant_id\tbeta\tstandard_error\nrs9\t8\t0\nrs2\t-.8\t1\n"})
    void invalidSummaries(String stats) throws IOException {
        fit("invalid", 2, stats, LD);
    }

    @ParameterizedTest
    @ValueSource(strings = {"variant_id\trs2\trs9\nrs9\t1\t-.1\nrs2\t-.1\t1\n",
            "variant_id\trs9\trs2\nrs9\t1\t-.1\nrs2\t.1\t1\n",
            "variant_id\trs9\trs2\nrs9\t1\t-.1\n"})
    void invalidPanels(String ld) throws IOException {
        fit("invalid", 2, STATS, ld);
    }

    @ParameterizedTest
    @ValueSource(strings = {"--effects 0", "--prior-variance 1.1", "--estimate-prior other",
            "--coverage 1.2", "--min-abs-corr 1.1", "--tol 0", "--max-iterations 0", "--missing-z other"})
    void invalidOptions(String flags) throws IOException {
        fit("invalid", 2, STATS, LD, flags.split(" "));
    }

    @Test void sampleSizeMustBePositiveAndFinite() throws IOException {
        Path matrix = Files.writeString(dir.resolve("matrix.tsv"), LD);
        invoke("zero", 2, STATS, matrix, "0");
        invoke("nan", 2, STATS, matrix, "NaN");
    }
}
