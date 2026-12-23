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
        for (int i = 0; i < changes.length; i += 2) opts.put(changes[i], changes[i+1]);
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
                int code = (bed[3 + bim.indexOf(w[0])*32 + index/4] >>> (2*(index%4))) & 3;
                if (code == 1) continue;
                double dose = code == 0 ? 2 : code == 2 ? 1 : 0;
                double f = Double.parseDouble(w[4]);
                double z = (dose - 2*f) / Math.sqrt(2*f*(1-f));
                for (int c = 0; c < 5; c++) expected[c] += z * Double.parseDouble(w[6+c]);
            }
            for (int c = 0; c < 5; c++) assertEquals(expected[c], Double.parseDouble(scored.get(target)[5+c]), 1e-11);
        }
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
