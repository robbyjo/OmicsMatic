/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PlinkPcaNativeTest {
    private static final Path EXAMPLE = Path.of("examples/plink-tools/pca");
    private static final String MEAN = "plink2-pca-all-mean";
    private static final String PAIR = "plink2-pca-founders-pairwise";
    @TempDir Path root;

    private Path run(String label, String recipe, int expected, String... changes) throws Exception {
        var opts = new LinkedHashMap<String,String>();
        var source = (Map<?,?>) SimpleJson.parse(Files.readString(EXAMPLE.resolve(recipe + ".json")));
        source.forEach((k,v) -> opts.put((String) k, (String) v));
        opts.remove("home");
        opts.put("pca-weights", opts.put("engine", "native"));
        opts.put("missing-genotypes", "allow");
        Path out = root.resolve(label);
        opts.put("out", out.toString());
        for (int i = 0; i < changes.length; i += 2) {
            if (changes[i+1] == null) opts.remove(changes[i]);
            else opts.put(changes[i], changes[i+1]);
        }
        var args = new ArrayList<String>();
        opts.forEach((key,value) -> { args.add("--" + key); args.add(value); });
        var text = new ByteArrayOutputStream();
        try (var sink = new PrintStream(text)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), sink, sink), text.toString());
        }
        for (String name : List.of("admission", "work", "upstream", "input.bed", "input.bim", "input.fam"))
            assertFalse(Files.exists(out.resolve(name)), name);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(text.toString().contains(code));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(f -> f.toString().endsWith(".tsv")), label);
            }
        }
        return out;
    }

    private static List<String[]> table(Path out, String name) throws IOException {
        return Files.readAllLines(out.resolve(name + ".tsv")).stream().skip(1).map(s -> s.split("\t",-1)).toList();
    }

    private Path targets(String name, String pairs) throws IOException {
        return Files.writeString(root.resolve(name + ".tsv"), "fid\tiid\n" + pairs);
    }

    private Path approximate(String label, int expected, String... changes) throws Exception {
        var options = new ArrayList<>(List.of("algorithm","approx", "seed","42",
                "pca-missing","mean", "pca-weights","plink2", "maximum-relative-eigen-residual","0.9"));
        Collections.addAll(options, changes);
        return run(label, MEAN, expected, options.toArray(String[]::new));
    }

    @Test void earlyLimitsAndRejectedPanelGiveActionableWarnings() throws Exception {
        Path rejected = approximate("missing-policy", 2, "missing-genotypes","error");
        String diagnostic = Files.readString(rejected.resolve("WARNINGS.md"));
        assertTrue(diagnostic.contains("MISSING_CALLS_PROHIBITED"), diagnostic);
        assertFalse(diagnostic.contains("upstream/variant-reference.tsv"));
        Path panel = Files.write(root.resolve("many.txt"), java.util.stream.IntStream.range(0,300)
                .mapToObj(i -> "ID"+i).toList());
        Path large = approximate("many",2,"variants",panel.toString(),"maximum-retained-mib","1");
        assertTrue(Files.readString(large.resolve("WARNINGS.md")).contains("panel storage limit"));
    }

    @Test void meanFitUsesIndependentMasksAndBimOrder() throws Exception {
        var panel = new ArrayList<>(Files.readAllLines(EXAMPLE.resolve("panel.txt")));
        Collections.reverse(panel);
        Path out = run("mean", MEAN, 0, "variants", Files.write(root.resolve("reverse.txt"), panel).toString());
        var values = table(out, "eigenvalues");
        assertEquals(5, values.size());
        assertEquals(5.705785248820284, Double.parseDouble(values.get(0)[1]), 1e-10);
        assertEquals(125, table(out,"spectrum").size());
        assertTrue(table(out, "eigen-quality").stream().allMatch(r -> r[3].equals("true")));
        var vectors = table(out, "eigenvectors");
        assertEquals(125, vectors.size());
        assertEquals("I3", vectors.get(0)[1]);
        assertEquals("I128", vectors.get(124)[1]);
        var weights = table(out, "projection-weights");
        assertEquals(Files.readAllLines(EXAMPLE.resolve("panel.txt")), weights.stream().map(r -> r[0]).toList());
        assertEquals("G", weights.get(0)[2]);
        assertEquals("T", weights.get(0)[3]);
        assertEquals(126 / 250.0, Double.parseDouble(weights.get(0)[4]));
        assertEquals("120", weights.get(1)[5]);
        assertFalse(Files.exists(out.resolve("projected.tsv")));
    }

    @Test void pairwiseWeightConventionsShareOneTransform() throws Exception {
        Path one = run("one", "plink1-pca-founders-pairwise", 0);
        Path two = run("two", PAIR, 0);
        for (String file : List.of("eigenvectors.tsv","eigenvalues.tsv","projection-weights.tsv"))
            assertEquals(-1L, Files.mismatch(one.resolve(file), two.resolve(file)), file);
        var eigen = table(one, "eigenvalues");
        var linear = table(one, "projection-weights");
        assertEquals("123", linear.get(0)[5]);
        assertEquals("118", linear.get(1)[5]);
        assertEquals(163 / 236.0, Double.parseDouble(linear.get(1)[4]));
        var a = table(one, "variant-weights");
        var b = table(two, "variant-weights");
        assertEquals(87, a.size());
        assertEquals(174, b.size());
        for (int i = 0; i < a.size(); i++) {
            String[] row = a.get(i), ref = b.get(2*i), alt = b.get(2*i+1);
            assertEquals(row[0], ref[0]);
            assertEquals(row[0], alt[0]);
            assertEquals("PLINK1_A1_A2", row[3]);
            assertEquals("PLINK2_REF_ALT", ref[3]);
            assertEquals(row[5], ref[6]);
            assertEquals(row[4], alt[6]);
            assertEquals(linear.get(i)[2], row[6]);
            for (int c = 0; c < 5; c++) {
                double scaled = Double.parseDouble(linear.get(i)[6+c]) * 87 * Math.sqrt(Double.parseDouble(eigen.get(c)[1]));
                assertEquals(scaled, Double.parseDouble(row[7+c]), 1e-12);
                assertEquals(scaled/2, Double.parseDouble(ref[7+c]), 1e-12);
                assertEquals(-scaled/2, Double.parseDouble(alt[7+c]), 1e-12);
            }
        }
    }

    @Test void projectionPreservesTargetOrderAndAppliesCenteredA1Dosages() throws Exception {
        Path roster = targets("targets","F11\tI129\nF1\tI1\n");
        Path out = run("projection", PAIR, 0, "project-samples", roster.toString());
        assertProjection(out);
    }

    private static double centered(byte[] bed, int variant, int sample, double f) {
        // This fixture has 128 FAM entries and therefore 32 bytes per marker.
        int code = (bed[3 + variant*32 + sample/4] >>> (2*(sample%4))) & 3;
        if (code == 1) return 0;
        double dose = code == 0 ? 2 : code == 2 ? 1 : 0;
        return (dose - 2*f) / Math.sqrt(2*f*(1-f));
    }

    private static void assertProjection(Path out) throws IOException {
        var scored = table(out, "projected");
        assertEquals(2, scored.size());
        assertArrayEquals(new String[]{"F11","I129","87","0","COMPLETE"}, Arrays.copyOf(scored.get(0),5));
        assertArrayEquals(new String[]{"F1","I1","49","38","PARTIALLY_IMPUTED"}, Arrays.copyOf(scored.get(1),5));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("projection targets have missing calls"));
        // Independently decode the first and last columns of this 128-sample fixture.
        byte[] bed = Files.readAllBytes(EXAMPLE.resolve("known.bed"));
        List<String> bim = Files.readAllLines(EXAMPLE.resolve("known.bim")).stream().map(s -> s.split("\\s+")[1]).toList();
        var weights = table(out, "projection-weights");
        for (int target = 0; target < 2; target++) {
            int index = target == 0 ? 127 : 0;
            double[] expected = new double[5];
            for (var w : weights) {
                double z = centered(bed, bim.indexOf(w[0]), index, Double.parseDouble(w[4]));
                for (int c = 0; c < 5; c++) expected[c] += z * Double.parseDouble(w[6+c]);
            }
            for (int c = 0; c < 5; c++) assertEquals(expected[c], Double.parseDouble(scored.get(target)[5+c]), 1e-11);
        }
    }

    @Test void randomizedFitReportsReducedSpectrumAndReproducibleScores() throws Exception {
        String targets = targets("project", "F11\tI129\nF1\tI1\n").toString();
        Path out = approximate("seed42", 0, "project-samples", targets);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("randomized"));
        var eigen = table(out,"eigenvalues");
        var quality = table(out,"eigen-quality");
        var spectrum = table(out,"spectrum");
        assertEquals(5, eigen.size());
        assertEquals(5, quality.size());
        assertEquals(2*5*(5+1), spectrum.size());
        for (int i = 0; i < spectrum.size(); i++) {
            String[] axis = spectrum.get(i);
            assertEquals(Integer.toString(i+1), axis[0]);
            assertEquals(Boolean.toString(i < 5), axis[2]);
            assertTrue(Double.isFinite(Double.parseDouble(axis[1])));
            if (i < 5) {
                assertArrayEquals(Arrays.copyOf(axis, 2), eigen.get(i));
                assertTrue(Double.parseDouble(axis[1]) > 0);
                assertEquals(axis[0], quality.get(i)[0]);
                assertEquals(0.9, Double.parseDouble(quality.get(i)[2]));
                assertEquals("true", quality.get(i)[3]);
            }
        }
        var vectors = table(out, "eigenvectors");
        var basis = table(EXAMPLE, "samples-all").stream().filter(r -> r[2].equals("yes")).toList();
        assertEquals(125, vectors.size());
        for (int i = 0; i < vectors.size(); i++) {
            assertEquals(7, vectors.get(i).length);
            assertArrayEquals(Arrays.copyOf(basis.get(i),2), Arrays.copyOf(vectors.get(i),2));
        }
        assertRandomizedWeightsAndResiduals(out, eigen, vectors, quality);
        assertProjection(out);

        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Randomized projections"));
        Path repeat = approximate("repeat", 0, "project-samples", targets);
        for (String name : List.of("eigenvalues","spectrum","eigen-quality","eigenvectors",
                "variant-weights","projection-weights","projected")) {
            String file = name + ".tsv";
            assertEquals(-1L, Files.mismatch(out.resolve(file), repeat.resolve(file)), name);
        }
        Path other = approximate("seed43", 0, "seed","43", "project-samples", targets);
        assertNotEquals(-1L, Files.mismatch(out.resolve("eigenvalues.tsv"), other.resolve("eigenvalues.tsv")));
    }

    private static void assertRandomizedWeightsAndResiduals(Path out, List<String[]> eigen,
            List<String[]> vectors, List<String[]> quality) throws IOException {
        var linear = table(out, "projection-weights");
        var half = table(out, "variant-weights");
        assertEquals(87, linear.size());
        assertEquals(174, half.size());
        assertEquals(Files.readAllLines(EXAMPLE.resolve("panel.txt")), linear.stream().map(r -> r[0]).toList());
        byte[] bed = Files.readAllBytes(EXAMPLE.resolve("known.bed"));
        var bim = Files.readAllLines(EXAMPLE.resolve("known.bim")).stream().map(s -> s.split("\\s+")[1]).toList();
        double[][] z = new double[87][125];
        for (int j = 0; j < linear.size(); j++) {
            String[] w = linear.get(j), ref = half.get(2*j), alt = half.get(2*j+1);
            assertEquals(w[0], ref[0]);
            assertEquals(w[0], alt[0]);
            assertEquals("PLINK2_REF_ALT", ref[3]);
            assertEquals(w[3], ref[6]);
            assertEquals(w[2], alt[6]);
            int marker = bim.indexOf(w[0]);
            // The fitted block in this fixture is FAM rows 3..127, inclusive.
            for (int i = 0; i < vectors.size(); i++)
                z[j][i] = centered(bed, marker, i+2, Double.parseDouble(w[4]));
            for (int c = 0; c < 5; c++) {
                double scaled = Double.parseDouble(w[6+c]) * 87 * Math.sqrt(Double.parseDouble(eigen.get(c)[1])) / 2;
                assertEquals(scaled, Double.parseDouble(ref[7+c]), 1e-12);
                assertEquals(-scaled, Double.parseDouble(alt[7+c]), 1e-12);
            }
        }
        // Recompute the residual on the original panel, independently of the reduced solver.
        for (int c = 0; c < 5; c++) {
            double lambda = Double.parseDouble(eigen.get(c)[1]);
            double[] v = new double[125], applied = new double[125];
            for (int i = 0; i < v.length; i++) v[i] = Double.parseDouble(vectors.get(i)[2+c]);
            for (double[] row : z) {
                double dot = 0;
                for (int i = 0; i < v.length; i++) dot += row[i] * v[i];
                for (int i = 0; i < v.length; i++) applied[i] += row[i] * dot / z.length;
            }
            double norm = 0, error = 0;
            for (int i = 0; i < v.length; i++) {
                norm = Math.hypot(norm, v[i]);
                error = Math.hypot(error, applied[i] - lambda * v[i]);
            }
            assertEquals(1, norm, 1e-10);
            double relative = error / (lambda * norm);
            assertTrue(relative > 1e-12 && relative <= 0.9);
            assertEquals(relative, Double.parseDouble(quality.get(c)[1]), 1e-10);
        }
    }

    @Test void randomizedFitRequiresExplicitCompatibleOptions() throws Exception {
        for (String key : List.of("seed","pca-missing","pca-weights","maximum-relative-eigen-residual"))
            approximate("missing-"+key, 2, key,null);
        approximate("pairwise", 2, "pca-missing","pairwise");
        approximate("plink1", 2, "pca-weights","plink1");
        approximate("exact-seed", 2, "algorithm","exact");
        approximate("bad-seed", 2, "seed","not-an-integer");
        approximate("invalid-tolerance", 2, "maximum-relative-eigen-residual","1");
    }

    @Test void randomizedFitRefusesInaccurateOrOversizedRequests() throws Exception {
        Path strict = approximate("strict", 2, "maximum-relative-eigen-residual","1e-15");
        assertTrue(Files.readString(strict.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("residual"));
        // With k=7 the reduced width is 112, greater than 87 markers but fewer than 125 samples.
        approximate("too-wide", 2, "components","7");
        approximate("work", 2, "maximum-quality-products","1");
        approximate("storage", 2, "components","6", "maximum-retained-mib","1");
        approximate("cells", 2, "maximum-cells",Long.toString(87L*125-1));
    }

    @Test void prohibitsMissingTargetsEvenWhenFitIsComplete() throws Exception {
        var complete = Files.readAllLines(EXAMPLE.resolve("panel.txt")).stream().filter(v -> !v.equals("V9")).toList();
        Path panel = Files.write(root.resolve("complete.txt"), complete);
        Path missing = targets("partial", "F1\tI1\n");
        Path out = run("strict", MEAN, 2, "missing-genotypes","error","variants",panel.toString(),"project-samples",missing.toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Projection targets have missing genotypes"));
    }

    @Test void invalidTargetAndWorkRequestsPublishOnlyDiagnostics() throws Exception {
        run("duplicate", MEAN, 2, "project-samples", targets("twice","F1\tI1\nF1\tI1\n").toString());
        run("fitted", MEAN, 2, "project-samples", targets("fit","F3\tI3\n").toString());
        run("badProfile", MEAN, 2, "pca-weights","plink1");
        run("approx", MEAN, 2, "algorithm","approx");
        run("work", MEAN, 2, "maximum-quality-products", Long.toString(87L*125*125-1));
        run("wrongEngineOption", MEAN, 2, "home",root.toString());
    }

    @Test void absentPanelSkipsWithoutPublishingCoordinates() throws Exception {
        run("absent", MEAN, 3, "variants", root.resolve("absent.txt").toString());
    }
}
