/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class GenefuCliTest {
    private static final double NA = Double.NaN;
    private static final double EPS = 1e-12;
    @TempDir Path dir;

    private String run(int exit, String... args) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = GenefuCli.run(args, stream, stream);
            String message = log.toString(UTF_8);
            assertEquals(exit, actual, message);
            return message;
        }
    }

    @Test void helpDescribesInputsWithoutLoadingSoftware() {
        String help = run(0, "--help");
        for (String flag : List.of("--expression", "--model", "--mapping", "--out"))
            assertTrue(help.contains(flag), help);
    }

    @Test void absentModelSkipsButUntrustedModelFailsWithoutPartialResults() throws Exception {
        Path expr = Files.writeString(dir.resolve("input.tsv"),
                "feature\ta\tb\tc\nA\t0\t2\t12\nB\t0\t4\t12\nC\t0\t6\t12\nD\t0\t8\t12\n");
        Path model = dir.resolve("genefu_2.46.0.tar.gz");
        for (int code : List.of(3, 2)) {
            if (code == 2) Files.writeString(model, "wrong content");
            Path out = dir.resolve("out" + code);
            String log = run(code, "--expression", expr.toString(), "--model", model.toString(),
                    "--out", out.toString());
            String tag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.contains(tag), log);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains(
                    code == 3 ? "skipped" : "failed"));
            assertFalse(Files.exists(out.resolve("predictions.tsv")));
            assertFalse(Files.exists(out.resolve("profiles.tsv")));
            assertFalse(Files.exists(out.resolve("work")));
        }
    }

    // Basal and LumB deliberately tie. The other columns have distinct rank permutations.
    private static final List<Pam50.Gene> PANEL = List.of(
            new Pam50.Gene("A", "1", new double[]{1, 5, 1, 1, 4}),
            new Pam50.Gene("B", "2", new double[]{2, 4, 3, 2, 3}),
            new Pam50.Gene("C", "3", new double[]{3, 3, 2, 3, 2}),
            new Pam50.Gene("D", "4", new double[]{4, 2, 5, 4, 1}),
            new Pam50.Gene("E", "5", new double[]{5, 1, 4, 5, 5}));

    private static Map<String, double[]> orderedInput() {
        var input = new LinkedHashMap<String, double[]>();
        input.put("absent", new double[]{1, 2, 3});
        for (int i = PANEL.size() - 1; i >= 0; i--)
            input.put(PANEL.get(i).probe(), new double[]{0, 2 * (i + 1), 12});
        return input;
    }

    @Test void typeSevenQuantilesNoClippingAndFirstWinner() {
        var result = Pam50.predict(PANEL, orderedInput(), null);
        assertEquals(List.of("A", "B", "C", "D", "E"), result.probes());
        // For [0,2,12], the two interpolated percentiles are 0.1 and 11.5.
        assertArrayEquals(new double[]{-58.0/57, -2.0/3, 62.0/57}, result.profiles()[0], EPS);
        var p = result.predictions().get(1);
        assertEquals(5, p.usable());
        assertEquals("Basal", p.rawSubtype());
        assertEquals("Basal", p.subtype());
        assertArrayEquals(new double[]{1, -1, 0.8, 1, 0}, p.cor(), EPS);
        assertArrayEquals(new double[]{5.0/14, 0, 4.0/14, 5.0/14, 0}, p.prob(), EPS);
        assertArrayEquals(new int[]{1, 0, 0, 0, 0}, p.crisp());
        assertEquals("Her2", result.predictions().get(0).subtype());
    }

    @Test void tiedExpressionUsesAverageRanks() {
        var input = orderedInput();
        input.get("C")[1] = 4;
        var p = Pam50.predict(PANEL, input, null).predictions().get(1);
        // [1,2.5,2.5,4,5] has centered sum of squares 9.5.
        double d = Math.sqrt(95);
        assertArrayEquals(new double[]{9.5/d, -9.5/d, 8.5/d, 9.5/d, 0.5/d}, p.cor(), EPS);
    }

    @Test void rankOnCompleteIntersectionWithinEachSample() {
        var input = orderedInput();
        input.get("C")[1] = NA;
        var result = Pam50.predict(PANEL, input, null);
        assertTrue(Double.isNaN(result.profiles()[2][1]));
        assertEquals(5, result.predictions().get(0).usable());
        assertEquals(4, result.predictions().get(1).usable());
        assertArrayEquals(new double[]{1, -1, 0.8, 1, 0.2}, result.predictions().get(1).cor(), EPS);
        input.remove("C");
        var sub = Pam50.predict(PANEL, input, null);
        assertEquals(List.of("A", "B", "D", "E"), sub.probes());
        assertArrayEquals(result.predictions().get(1).cor(), sub.predictions().get(1).cor(), EPS);
        input.remove("A");
        var thin = Pam50.predict(PANEL, input, null).predictions().get(1);
        assertEquals(3, thin.usable());
        assertEquals("Basal", thin.rawSubtype());
        assertNoResult(thin);
    }

    @Test void mappedProbesUsePenalizedSampleDeviationAndStableInputOrder() {
        var input = new LinkedHashMap<String, double[]>();
        var mapping = new HashMap<String, String>();
        input.put("empty", new double[]{NA, NA, NA, NA, NA, NA});
        input.put("one", new double[]{0, NA, NA, NA, NA, NA});
        input.put("sparse", new double[]{0, 4, NA, NA, NA, NA});
        input.put("complete", new double[]{0, 0, 0, 0, 0, 4});
        for (String key : input.keySet()) mapping.put(key, "2");
        for (String key : List.of("z", "a", "x", "y", "weak", "strong", "unmapped"))
            input.put(key, new double[]{0, 1, 2, 3, 4, 5});
        input.get("strong")[5] = 25;
        mapping.putAll(Map.of("z", "1", "a", "1", "x", "4", "y", "NA", "weak", "3", "strong", "3"));
        // sparse has larger SD, but the complete probe wins after accounting for missingness.
        var result = Pam50.predict(PANEL, input, mapping);
        assertEquals(List.of("z", "complete", "strong", "x"), result.probes());
    }

    @Test void probeNamesAreExactAndMappingMustHaveOverlap() {
        var input = Map.of("a", new double[]{1, 2, 3});
        assertThrows(IllegalArgumentException.class, () -> Pam50.predict(PANEL, input, null));
        assertThrows(IllegalArgumentException.class,
                () -> Pam50.predict(PANEL, orderedInput(), Map.of("A", "99")));
    }

    private static void assertNoResult(Pam50.Prediction p) {
        assertEquals("NA", p.subtype());
        assertArrayEquals(new int[5], p.crisp());
        assertTrue(Arrays.stream(p.prob()).allMatch(Double::isNaN));
    }

    @Test void nonpositiveCorrelationsRetainRawClassWithoutNormalizableWeights() {
        var descending = new ArrayList<Pam50.Gene>();
        for (int i = 0; i < PANEL.size(); i++) {
            double[] scores = new double[5];
            Arrays.fill(scores, 5 - i);
            descending.add(new Pam50.Gene(PANEL.get(i).probe(), Integer.toString(i + 1), scores));
        }
        var p = Pam50.predict(descending, orderedInput(), null).predictions().get(1);
        assertArrayEquals(new double[]{-1, -1, -1, -1, -1}, p.cor(), EPS);
        assertEquals("Basal", p.rawSubtype());
        assertNoResult(p);
    }

    @Test void constantSampleRanksCannotSupportAClassification() {
        var input = orderedInput();
        for (double[] row : input.values()) row[1] = 6;
        var p = Pam50.predict(PANEL, input, null).predictions().get(1);
        assertEquals(5, p.usable());
        assertTrue(Arrays.stream(p.cor()).allMatch(Double::isNaN));
        assertEquals("Basal", p.rawSubtype());
        assertNoResult(p);
    }

    @Test void zeroQuantileRangePreservesInfinityForRanksButOmitsZeroOverZero() {
        var input = new LinkedHashMap<String, double[]>();
        for (var gene : PANEL) {
            double[] row = new double[42];
            row[0] = gene.probe().equals("A") ? -1 : 1;
            input.put(gene.probe(), row);
        }
        var result = Pam50.predict(PANEL, input, null);
        assertEquals(Double.NEGATIVE_INFINITY, result.profiles()[0][0]);
        assertEquals(Double.POSITIVE_INFINITY, result.profiles()[1][0]);
        assertTrue(Double.isNaN(result.profiles()[1][1]));
        assertEquals(5, result.predictions().get(0).usable());
        assertEquals(0, result.predictions().get(1).usable());
        assertNoResult(result.predictions().get(1));
    }

    @Test void missingPanelGuardUsesStrictGreaterThanNinetyPercent() {
        var input = new LinkedHashMap<String, double[]>();
        for (var gene : PANEL) {
            double[] row = new double[10];
            Arrays.fill(row, NA);
            input.put(gene.probe(), row);
        }
        input.get("A")[0] = 1;
        input.get("A")[1] = 2;
        input.get("B")[0] = 2;
        input.get("B")[1] = 3;
        input.get("C")[0] = 4;
        var boundary = Pam50.predict(PANEL, input, null);
        assertEquals("Basal", boundary.predictions().get(0).rawSubtype());
        assertTrue(Double.isFinite(boundary.profiles()[0][0]));
        input.get("C")[0] = NA;
        var sparse = Pam50.predict(PANEL, input, null);
        for (double[] row : sparse.profiles()) assertTrue(Arrays.stream(row).allMatch(Double::isNaN));
        for (var p : sparse.predictions()) {
            assertEquals("NA", p.rawSubtype());
            assertNoResult(p);
        }
    }
}
