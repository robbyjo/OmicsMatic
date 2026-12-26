/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.IntPredicate;
import java.util.stream.IntStream;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.xwas.LdscHeritability;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class LdscH2BatchTest {
    private static final int ROWS = 128;
    private static final int M = 100_000;
    private static final int BLOCKS = 4;
    private static final String SINGLE = "trait\tfile\nheight\ta.tsv\n";
    private static final IntPredicate ALL = i -> true;
    @TempDir Path dir;

    private static double ld(int i) { return 1 + i / 13.0; }
    private static double weight(int i) { return 1 + (i % 11) / 5.0; }
    private static int sampleSize(int i) { return 85_000 + 100 * i; }

    // Exact squares on both sides of the default cutoff and at the explicit cutoff.
    private static double z(int i) {
        return switch (i) {
            case 10 -> 6;
            case 23 -> 5;
            case 31 -> -5;
            case 55 -> 4;
            case 73 -> -7;
            default -> (i % 2 == 0 ? -1 : 1) * Math.sqrt(1.25 + .28 * ld(i) + .06 * (i % 7));
        };
    }

    private void prepare(String traits) throws IOException {
        Path folder = Files.createDirectory(dir.resolve("study"));
        Files.writeString(folder.resolve("traits.tsv"), traits);
        var lines = new StringBuilder("CHR\tSNP\tBP\tL2\tW_L2\n");
        for (int i = 0; i < ROWS; i++)
            lines.append("1\trs").append(i + 1).append('\t').append(100 + i).append('\t')
                    .append(ld(i)).append('\t').append(weight(i)).append('\n');
        Files.writeString(dir.resolve("ld.tsv"), lines);
    }

    private void writeTrait(String name, IntPredicate use) throws IOException {
        // An off-panel row and reversed order expose positional joins and incorrect jackknife blocks.
        var lines = new StringBuilder("SNP\tZ\tN\noff_panel\t8\t5000\n");
        for (int i = ROWS - 1; i >= 0; i--) {
            if (use.test(i))
                lines.append("rs").append(i + 1).append('\t').append(z(i)).append('\t')
                        .append(sampleSize(i)).append('\n');
        }
        Path path = dir.resolve("study").resolve(name);
        if (name.endsWith(".gz")) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
                stream.write(lines.toString().getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, lines);
    }

    private static LdscHeritability.Result expected(IntPredicate use, Double intercept, Double twoStep) {
        return expected(use, intercept, twoStep, 1);
    }

    private static LdscHeritability.Result expected(IntPredicate use, Double intercept, Double twoStep,
                                                    double nFactor) {
        int[] keep = IntStream.range(0, ROWS).filter(use).toArray();
        double[][] x = new double[4][keep.length];
        for (int j = 0; j < keep.length; j++) {
            int i = keep[j];
            x[0][j] = z(i) * z(i);
            x[1][j] = ld(i);
            x[2][j] = weight(i);
            x[3][j] = sampleSize(i) * nFactor;
        }
        return LdscHeritability.fit(x[0], x[1], x[2], x[3], M, BLOCKS, intercept, twoStep);
    }

    private Path output(String file) { return dir.resolve("results").resolve(file); }

    private void run(int expectedCode, String... options) {
        runInto(output(""), expectedCode, options);
    }

    private void runInto(Path target, int expectedCode, String... options) {
        var args = new ArrayList<>(List.of("h2-batch", "--traits", dir.resolve("study/traits.tsv").toString(),
                "--reference", dir.resolve("ld.tsv").toString(), "--m", Integer.toString(M),
                "--n-blocks", Integer.toString(BLOCKS), "--out", target.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var console = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            int code = LdscToolsCli.run(args.toArray(String[]::new), console, console);
            assertEquals(expectedCode, code, bytes.toString(StandardCharsets.UTF_8));
        }
    }

    private List<Map<String,String>> table(String file) throws IOException {
        var lines = Files.readAllLines(output(file));
        String[] header = lines.get(0).split("\t", -1);
        var rows = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(header.length, fields.length, file);
            var row = new HashMap<String,String>();
            for (int i = 0; i < header.length; i++) assertNull(row.put(header[i], fields[i]), header[i]);
            rows.add(row);
        }
        return rows;
    }

    private Map<String,String> row(String file, String trait) throws IOException {
        var matches = table(file).stream().filter(r -> trait.equals(r.get("trait"))).toList();
        assertEquals(1, matches.size(), file + " rows for " + trait);
        return matches.get(0);
    }

    private void check(String name, LdscHeritability.Result fit, double factor) throws IOException {
        var status = row("traits.tsv", name);
        assertEquals("OK", status.get("status"));
        assertEquals(fit.rows(), Integer.parseInt(status.get("retained")));
        var estimate = row("estimates.tsv", name);
        assertEquals(factor == 1 ? "observed" : "liability", estimate.get("scale"));
        var expected = Map.of("observed_h2", fit.h2(), "observed_se", fit.h2StandardError(),
                "intercept", fit.intercept(), "mean_chisq", fit.meanChiSquare(), "lambda_gc", fit.lambdaGc(),
                "h2", fit.h2() * factor, "se", fit.h2StandardError() * factor);
        expected.forEach((key, value) -> assertEquals(value, Double.parseDouble(estimate.get(key)), 1e-10,
                name + " " + key));
    }

    @Test void fitsDisjointPanelsInReferenceOrderAndConvertsOnlyBinaryTraits() throws IOException {
        prepare("trait\tfile\tsample_prevalence\tpopulation_prevalence\n"
                + "height\ta.tsv\tNA\tNA\ncase\tb.tsv.gz\t0.25\t0.5\n");
        IntPredicate first = i -> i % 3 == 0;
        writeTrait("a.tsv", first);
        writeTrait("b.tsv.gz", first.negate());
        run(0, "--audit-variants", "yes", "--no-config", "--no-log");
        assertEquals(2, table("traits.tsv").size());
        assertEquals(2, table("estimates.tsv").size());
        check("height", expected(first, null, 30.0), 1);
        // K = 1/2 gives a normal threshold of zero and density squared 1/(2 pi).
        check("case", expected(first.negate(), null, 30.0), 2 * Math.PI / 3);
        assertEquals(2 * BLOCKS, table("deletes.tsv").size());
        var audit = table("variants.tsv");
        assertTrue(audit.stream().anyMatch(r -> r.containsValue("rs1")));
        assertTrue(audit.stream().anyMatch(r -> r.containsValue("rs128")));
    }

    @Test void defaultTwoStepUsesLargeValuesOnlyForFinalSlope() throws IOException {
        prepare(SINGLE);
        writeTrait("a.tsv", ALL);
        run(0);
        var fit = expected(ALL, null, 30.0);
        assertEquals(ROWS - 2, fit.step1Rows());
        check("height", fit, 1);
        assertFalse(Files.exists(output("variants.tsv")));
    }

    @Test void explicitTwoStepExcludesEqualityOnlyFromIntercept() throws IOException {
        prepare(SINGLE);
        writeTrait("a.tsv", ALL);
        run(0, "--intercept-h2", "free", "--two-step", "25");
        var fit = expected(ALL, null, 25.0);
        assertEquals(ROWS - 4, fit.step1Rows());
        check("height", fit, 1);
    }

    @Test void maxChiSquareAlsoDropsEqualityFromFinalEstimate() throws IOException {
        prepare(SINGLE);
        writeTrait("a.tsv", ALL);
        run(0, "--two-step", "off", "--chisq-max", "25");
        var fit = expected(i -> i != 10 && i != 23 && i != 31 && i != 73, null, null);
        check("height", fit, 1);
    }

    @Test void fixedInterceptDisablesAutomaticTwoStep() throws IOException {
        prepare(SINGLE);
        writeTrait("a.tsv", ALL);
        run(0, "--intercept-h2", "1.14");
        check("height", expected(ALL, 1.14, null), 1);
    }

    @Test void fixedInterceptConflictsWithExplicitCutoff() throws IOException {
        prepare(SINGLE);
        writeTrait("a.tsv", ALL);
        run(2, "--intercept-h2", "1", "--two-step", "30");
        assertFalse(Files.exists(output("estimates.tsv")) && Files.readAllLines(output("estimates.tsv")).size() > 1);
    }

    private void partialBatch(String status) throws IOException {
        assertEquals(2, table("traits.tsv").size());
        assertEquals(status, row("traits.tsv", "other").get("status"));
        assertEquals(1, table("estimates.tsv").size());
        assertEquals(BLOCKS, table("deletes.tsv").size());
        check("height", expected(ALL, null, 30.0), 1);
        String warning = Files.readString(output("WARNINGS.md"));
        assertTrue(warning.contains(status) && warning.contains("other"), warning);
    }

    @Test void missingInputSkipsOnlyAffectedTrait() throws IOException {
        prepare(SINGLE + "other\tmissing.tsv\n");
        writeTrait("a.tsv", ALL);
        run(3);
        partialBatch("SKIP3");
    }

    @ParameterizedTest
    @ValueSource(strings = {"rs1\t1.3\t10000", "rs2\tNaN\t10000", "rs2\t1.3\t0"})
    void invalidInputFailsOnlyAffectedTrait(String malformed) throws IOException {
        prepare(SINGLE + "other\tinvalid.tsv\n");
        writeTrait("a.tsv", ALL);
        writeTrait("invalid.tsv", i -> i != 1);
        Files.writeString(dir.resolve("study/invalid.tsv"), malformed + "\n", StandardOpenOption.APPEND);
        run(2);
        partialBatch("FAIL2");
    }

    private void checkSampleSize(String trait, IntPredicate retained, double nFactor,
                                 double liabilityFactor) throws IOException {
        var fit = expected(retained, null, 30.0, nFactor);
        check(trait, fit, liabilityFactor);
        double input = IntStream.range(0, ROWS).filter(retained).map(LdscH2BatchTest::sampleSize)
                .average().orElseThrow();
        var sizes = row("sample-sizes.tsv", trait);
        assertEquals(fit.rows(), Integer.parseInt(sizes.get("retained")));
        assertEquals(nFactor, Double.parseDouble(sizes.get("n_factor")));
        assertEquals(input, Double.parseDouble(sizes.get("mean_input_n")), 1e-9);
        assertEquals(input * nFactor, Double.parseDouble(sizes.get("mean_effective_n")), 1e-9);
        var estimate = row("estimates.tsv", trait);
        assertEquals(input * nFactor, Double.parseDouble(estimate.get("mean_n")), 1e-9);
        assertEquals(liabilityFactor, Double.parseDouble(estimate.get("factor")), 1e-12);
    }

    @Test void factorsScaleEachRetainedNBeforeFittingWithoutChangingVariantAudits() throws IOException {
        prepare("trait\tfile\tsample_prevalence\tpopulation_prevalence\n"
                + "height\ta.tsv\tNA\tNA\ncase\tb.tsv.gz\t0.25\t0.5\n");
        IntPredicate subset = i -> i % 3 != 0;
        writeTrait("a.tsv", ALL);
        writeTrait("b.tsv.gz", subset);
        Path original = dir.resolve("unscaled");
        runInto(original, 0, "--audit-variants", "yes", "--chisq-max", "40");
        assertFalse(Files.exists(original.resolve("sample-sizes.tsv")));

        // Reversed map order and fractional effective N expose positional lookup and rounding.
        Path factors = Files.writeString(dir.resolve("factors.tsv"), "trait\tn_factor\ncase\t0.625\nheight\t1.25\n");
        run(0, "--audit-variants", "yes", "--chisq-max", "40", "--n-factors", factors.toString());
        for (String file : List.of("traits.tsv", "variants.tsv"))
            assertEquals(-1L, Files.mismatch(original.resolve(file), output(file)), file);
        assertEquals("trait\tretained\tn_factor\tmean_input_n\tmean_effective_n",
                Files.readAllLines(output("sample-sizes.tsv")).get(0));
        assertEquals(2, table("sample-sizes.tsv").size());
        // rs74 fails the final cutoff. rs11 is retained although omitted from the intercept fit.
        IntPredicate retained = i -> i != 73;
        checkSampleSize("height", retained, 1.25, 1);
        checkSampleSize("case", retained.and(subset), .625, 2 * Math.PI / 3);
    }

    @Test void factorOverflowRejectsOnlyTheAffectedTrait() throws IOException {
        prepare(SINGLE + "other\tb.tsv\n");
        writeTrait("a.tsv", ALL);
        writeTrait("b.tsv", ALL);
        Path factors = Files.writeString(dir.resolve("factors.tsv"), "trait\tn_factor\nheight\t1\nother\t1e305\n");
        run(2, "--n-factors", factors.toString());
        partialBatch("FAIL2");
        assertEquals(1, table("sample-sizes.tsv").size());
        checkSampleSize("height", ALL, 1, 1);
    }

    @Test void noScalingOfExcludedOrOffPanelRows() throws IOException {
        prepare(SINGLE);
        writeTrait("a.tsv", i -> i != 73);
        Path file = dir.resolve("study/a.tsv");
        Files.writeString(file, Files.readString(file).replace("off_panel\t8\t5000", "off_panel\t8\t1e308")
                + "rs74\t-7\t1e308\n");
        Path factors = Files.writeString(dir.resolve("factors.tsv"), "trait\tn_factor\nheight\t2\n");
        run(0, "--n-factors", factors.toString(), "--chisq-max", "40");
        checkSampleSize("height", i -> i != 73, 2, 1);
    }

    private void noFactorResults(int code, Path factors) throws IOException {
        prepare(SINGLE + "other\tb.tsv\n");
        writeTrait("a.tsv", ALL);
        writeTrait("b.tsv", ALL);
        run(code, "--n-factors", factors.toString());
        assertTrue(Files.readString(output("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.readString(output("analysis-status.json")).contains("\"admitted_traits\":0"));
        for (String file : List.of("estimates.tsv", "deletes.tsv", "sample-sizes.tsv"))
            assertTrue(Files.notExists(output(file)) || table(file).isEmpty(), file);
    }

    @Test void missingFactorFileSkipsTheBatch() throws IOException {
        noFactorResults(3, dir.resolve("absent.tsv"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"trait\tfactor\nheight\t1\nother\t1\n", "n_factor\ttrait\n1\theight\n1\tother\n",
            "trait\tn_factor\nheight\t1\n", "trait\tn_factor\nheight\t1\nother\t1\nextra\t1\n",
            "trait\tn_factor\nheight\t1\nother\t1\nother\t1\n", "trait\tn_factor\nheight\t1\nother\t0\n",
            "trait\tn_factor\nheight\t1\nother\t-2\n", "trait\tn_factor\nheight\t1\nother\tNaN\n",
            "trait\tn_factor\nheight\t1\nother\t1e999\n", "trait\tn_factor\nheight\t1\nother\t\n"})
    void invalidSharedFactorFileRejectsEveryTrait(String content) throws IOException {
        noFactorResults(2, Files.writeString(dir.resolve("factors.tsv"), content));
    }
}
