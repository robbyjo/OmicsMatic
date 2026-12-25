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
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SaigeNativeGrmTest {
    @TempDir Path temp;

    private static final int[] TWINS = {2, 2, 0, 0};

    /** Four samples per byte. Entries are A1 dosages with -1 for a missing call. */
    private void bed(int[]... variants) throws IOException {
        var data = new ByteArrayOutputStream();
        data.writeBytes(new byte[]{0x6c, 0x1b, 1});
        var bim = new StringBuilder();
        int index = 0;
        for (int[] doses : variants) {
            assertEquals(4, doses.length);
            int packed = 0;
            for (int i = 0; i < 4; ++i) {
                int code = switch (doses[i]) {
                    case 2 -> 0;
                    case -1 -> 1;
                    case 1 -> 2;
                    case 0 -> 3;
                    default -> throw new AssertionError("Invalid dosage in test");
                };
                packed |= code << (2 * i);
            }
            data.write(packed);
            bim.append("1 v").append(++index).append(" 0 ").append(index).append(" A G\n");
        }
        Files.write(temp.resolve("cohort.bed"), data.toByteArray());
        Files.writeString(temp.resolve("cohort.bim"), bim);
        // Deliberately nonalphabetical IIDs, independent of family IDs.
        Files.writeString(temp.resolve("cohort.fam"),
                "f1 z 0 0 1 -9\nf1 b 0 0 2 -9\nf2 a 0 0 0 -9\nf2 d 0 0 0 -9\n");
    }

    private Path recipe(int k, double cutoff, double maf, int entries) throws IOException {
        var args = Map.of("version", 1, "operation", "sparse-grm", "genotypes", "cohort",
                "genotype_coding", "diploid-autosomal-plink-bed", "assembly", "synthetic-test",
                "parameters", Map.of("random_markers", k, "relatedness_cutoff", cutoff,
                        "min_maf", maf, "max_missing", .5, "diagonal", "observed", "seed", 1),
                "resources", Map.of("threads", 1, "memory_chunk_gib", .1, "max_matrix_entries", entries));
        return Files.writeString(temp.resolve("recipe.json"), RegenieRuntime.json(args));
    }

    private Path invoke(int expected, String name, Path recipe, String... options) {
        Path out = temp.resolve(name);
        var args = new ArrayList<>(List.of("--recipe", recipe.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int status = SaigeToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, status, () -> args + "\n" + log.toString(StandardCharsets.UTF_8));
        }
        return out;
    }

    private Path run(int code, String name, Path recipe, String... options) {
        var args = new ArrayList<>(List.of("--engine", "native"));
        args.addAll(List.of(options));
        return invoke(code, name, recipe, args.toArray(String[]::new));
    }

    private static Map<?,?> metadata(Path out, String file) throws Exception {
        return SaigeGrmInputs.map(SimpleJson.parse(Files.readString(out.resolve(file))));
    }

    /** Read the stored triangle independently of the production audit. */
    private static Map<String,Double> entries(Path out) throws IOException {
        var lines = Files.readAllLines(out.resolve("grm.mtx"));
        assertEquals("%%MatrixMarket matrix coordinate real symmetric", lines.get(0));
        var records = lines.stream().filter(s -> !s.isBlank() && !s.startsWith("%")).toList();
        String[] dims = records.get(0).trim().split("\\s+");
        assertArrayEquals(new String[]{"4", "4", Integer.toString(records.size() - 1)}, dims);
        var values = new HashMap<String,Double>();
        for (String row : records.subList(1, records.size())) {
            String[] fields = row.trim().split("\\s+");
            assertEquals(3, fields.length);
            int i = Integer.parseInt(fields[0]), j = Integer.parseInt(fields[1]);
            assertTrue(i >= j && j >= 1 && i <= 4, row);
            double x = Double.parseDouble(fields[2]);
            assertTrue(Double.isFinite(x));
            assertNull(values.put(i + "," + j, x), row);
        }
        for (int i = 1; i <= 4; i++) assertTrue(values.containsKey(i + "," + i));
        return values;
    }

    private static void noResult(Path out) throws IOException {
        assertFalse(Files.exists(out.resolve("grm.mtx")));
        assertFalse(Files.exists(out.resolve("results.json")));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
    }

    @Test void observedDiagonalAndCanonicalFilesCanBeCheckedByTheNullFit() throws Exception {
        bed(TWINS);
        Path out = run(0, "native", recipe(1, .125, .1, 6));
        var matrix = entries(out);
        assertEquals(Set.of("1,1", "2,2", "3,3", "4,4", "2,1", "4,3"), matrix.keySet());
        for (double value : matrix.values()) assertEquals(2, value, 1e-6);
        assertEquals(List.of("z", "b", "a", "d"), Files.readAllLines(out.resolve("sample-ids.txt")));
        assertTrue(Files.size(out.resolve("markers.tsv")) > 0);
        assertEquals("completed-with-review-warnings", metadata(out, "analysis-status.json").get("status"));
        var results = metadata(out, "results.json");
        var audit = metadata(out, "native-audit.json");
        assertEquals("sparse-grm", results.get("operation"));
        assertEquals("synthetic-test", audit.get("assembly_declaration"));
        assertEquals(FollowupSupport.hash(out.resolve("native-audit.json")), results.get("native_audit_sha256"));
        for (String file : List.of("grm.mtx", "sample-ids.txt")) {
            String key = file.equals("grm.mtx") ? "grm_sha256" : "sample_ids_sha256";
            assertEquals(FollowupSupport.hash(out.resolve(file)), results.get(key));
            assertEquals(results.get(key), audit.get(key));
        }
    }

    @Test void sampledScreenMayMissPairsAndRefinementRejectsFalsePositives() throws Exception {
        // R sample.int(3, 1) with seed 1 draws the first marker. Its candidate
        // pairs (3,1) and (4,2) have negative full-panel coefficients.
        bed(new int[]{2, 0, 2, 0}, TWINS, TWINS);
        Path input = recipe(1, .5, .1, 10);
        Path sampled = run(0, "default", input);
        Path repeated = run(0, "repeated", input, "--pair-screen", "sampled");
        assertEquals(4, entries(sampled).size());
        for (String file : List.of("grm.mtx", "markers.tsv", "sample-ids.txt"))
            assertEquals(-1, Files.mismatch(sampled.resolve(file), repeated.resolve(file)), file);
        String warning = Files.readString(sampled.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.contains("pair") && (warning.contains("screen") || warning.contains("sampl")), warning);
        assertFalse(Files.exists(sampled.resolve("pairs.tsv")));
        Path all = run(0, "all", input, "--pair-screen", "all");
        var exhaustive = entries(all);
        assertEquals(3, Files.readAllLines(all.resolve("pairs.tsv")).size());
        assertEquals(FollowupSupport.hash(all.resolve("pairs.tsv")), metadata(all,"results.json").get("pairs_sha256"));
        assertEquals(6, exhaustive.size());
        assertEquals(2.0 / 3, exhaustive.get("2,1"), 1e-6);
        assertEquals(2.0 / 3, exhaustive.get("4,3"), 1e-6);
    }

    @Test void equalityAtThePositiveRelatednessCutoffIsIncluded() throws Exception {
        bed(new int[]{0, 0, 1, 1});
        double value = entries(run(0, "baseline", recipe(1, .1, .1, 10),
                "--pair-screen", "all")).get("2,1");
        assertEquals(2.0 / 3, value, 1e-6);
        assertEquals(6, entries(run(0, "equal", recipe(1, value, .1, 10),
                "--pair-screen", "all")).size());
        assertEquals(4, entries(run(0, "above", recipe(1, Math.nextUp((float) value), .1, 10),
                "--pair-screen", "all")).size());
    }

    @Test void missingCallsAreRoundedBeforeMafAndMissingnessRemainsObserved() throws Exception {
        // A1 mean 0.5 rounds to 1, giving [0,1,1,1], p=3/8 after imputation.
        // Marker 2 fails MAF and marker 3 fails the observed missingness cap.
        bed(new int[]{0, 1, -1, -1}, new int[]{0, 0, 1, -1}, new int[]{1, -1, -1, -1});
        Path input = recipe(1, .125, .30, 10);
        Path screened = run(0, "screened", input);
        var partial = entries(screened);
        // The original half-open loop skips (2,3) in a four-sample panel.
        assertEquals(6, partial.size());
        assertFalse(partial.containsKey("3,2"));
        assertTrue(Files.readString(screened.resolve("WARNINGS.md")).contains("[2, 3]"));
        var matrix = entries(run(0, "missing", input, "--pair-screen", "all"));
        assertEquals(7, matrix.size());
        assertEquals(1.2, matrix.get("1,1"), 1e-6);
        for (int i = 2; i <= 4; i++)
            for (int j = 2; j <= i; j++) assertEquals(2.0 / 15, matrix.get(i + "," + j), 1e-6);
    }

    @Test void observedZeroDiagonalsRemainExplicit() throws Exception {
        bed(new int[]{2, 1, 0, 1});
        var matrix = entries(run(0, "zero", recipe(1, .1, .1, 4)));
        assertEquals(4, matrix.size());
        assertEquals(0, matrix.get("2,2"), 0);
        assertEquals(0, matrix.get("4,4"), 0);
    }

    @Test void insufficientEligibleMarkersStopsSamplingButNotAnAllPairScan() throws Exception {
        bed(TWINS, new int[]{0, 0, 0, 0});
        Path input = recipe(2, .1, .1, 10);
        noResult(run(2, "screen", input));
        assertEquals(6, entries(run(0, "full", input, "--pair-screen", "all")).size());
    }

    @Test void matrixEntryLimitIncludesTheDiagonalAndWithholdsPartialTables() throws Exception {
        bed(TWINS);
        noResult(run(2, "short", recipe(1, .125, .1, 5)));
        noResult(run(2, "tiny", recipe(1, .125, .1, 3), "--pair-screen", "all"));
    }

    @Test void allMissingAndNoUsableMarkersAreInvalid() throws Exception {
        Path input = recipe(1, .125, .1, 10);
        bed(new int[]{-1, -1, -1, -1});
        noResult(run(2, "all-missing", input));
        bed(new int[]{0, 0, 0, 0});
        noResult(run(2, "monomorphic", input, "--pair-screen", "all"));
    }

    @Test void absentInputsSkipWithRecoveryInstructions() throws Exception {
        Path missing = run(3, "absent-file", temp.resolve("absent.json"));
        bed(TWINS);
        Files.delete(temp.resolve("cohort.bed"));
        Path bed = run(3, "absent-bed", recipe(1, .125, .1, 10));
        for (Path out : List.of(missing, bed)) {
            noResult(out);
            String warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
            assertTrue(warning.contains("skip") && warning.contains("action"), warning);
        }
    }

    @Test void fullScanDoesNotRequireAFeasibleMarkerDraw() throws Exception {
        bed(TWINS);
        Path input = recipe(5_000, .125, .05, 10);
        noResult(run(2, "small", input));
        assertEquals(6, entries(run(0, "all", input, "--pair-screen", "all")).size());
    }

    @Test void oddPanelTailAndParallelRowsHaveTheExpectedOrdering() throws Exception {
        bed(new int[]{0, 0, 2, 2});
        Files.writeString(temp.resolve("cohort.fam"), "f1 z 0 0 1 -9\nf1 b 0 0 2 -9\nf2 a 0 0 0 -9\n");
        // A1 calls are [0,2,0]. The final pair (1,3) is the only positive one.
        Files.write(temp.resolve("cohort.bed"), new byte[]{0x6c, 0x1b, 1, 0x33});
        Path recipe = recipe(1, .1, .05, 10);
        Path sampled = run(0, "small", recipe);
        assertEquals("3 3 3", Files.readAllLines(sampled.resolve("grm.mtx")).get(1));
        assertTrue(Files.readString(sampled.resolve("WARNINGS.md")).contains("[1, 3]"));
        Path complete = run(0, "complete", recipe, "--pair-screen", "all");
        assertEquals("3 3 4", Files.readAllLines(complete.resolve("grm.mtx")).get(1));
        String original = Files.readString(recipe);
        String parallel = original.replaceAll("\"threads\"\\s*:\\s*1", "\"threads\":3");
        assertNotEquals(original, parallel);
        Files.writeString(recipe, parallel);
        Path triple = run(0, "three", recipe, "--pair-screen", "all");
        assertEquals(-1, Files.mismatch(complete.resolve("grm.mtx"), triple.resolve("grm.mtx")));
    }

    @Test void incompatibleModesAndExistingOutputsAreRejected() throws Exception {
        bed(TWINS);
        Path input = recipe(1, .125, .1, 10);
        invoke(2, "engine", input, "--engine", "unknown");
        invoke(2, "original", input, "--pair-screen", "all");
        run(2, "mode", input, "--pair-screen", "unknown");
        run(2, "home", input, "--home", temp.toString());
        Path owned = Files.createDirectory(temp.resolve("existing"));
        Files.writeString(owned.resolve("keep"), "original");
        run(2, "existing", input);
        assertEquals("original", Files.readString(owned.resolve("keep")));
        assertFalse(Files.exists(owned.resolve("grm.mtx")));
    }
}
