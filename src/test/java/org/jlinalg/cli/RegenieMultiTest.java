/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class RegenieMultiTest {
    @TempDir Path dir;
    private Path prefix, model, phenotype, index, p0, p1;
    private static final String FIRST = "Y1 predictions/p0.loco\n";
    private static final String SECOND = "Y2\tpredictions/p1.loco\n";
    private static final String FIELDS = "CHROM\tGENPOS\tID\tALLELE0\tALLELE1\tA1FREQ\tN\tTEST\tBETA\tSE\tCHISQ\tLOG10P";

    @BeforeEach void prepare() throws IOException {
        prefix = dir.resolve("two chromosomes");
        var fam = new StringBuilder();
        for (int i = 1; i <= 8; i++) fam.append("A i_").append(i).append(" 0 0 1 -9\n");
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(Path.of(prefix + ".bim"), "1 rs1 0 101 A C\n2 rs2 0 202 G T\n");
        // BIM A1 counts in FAM order are 2 2 1 0 1 0 2 1 and 0 0 1 1 2 2 1 0.
        Files.write(Path.of(prefix + ".bed"), new byte[]{
                0x6c, 0x1b, 1, (byte) 0xe0, (byte) 0x8e, (byte) 0xaf, (byte) 0xe0});
        model = Files.createDirectory(dir.resolve("step one"));
        phenotype = model.resolve("phenotypes.tsv");
        writeTraits(false);
        Path predictions = Files.createDirectory(model.resolve("predictions"));
        p0 = Files.writeString(predictions.resolve("p0.loco"),
                "FID_IID A_i_8 A_i_7 A_i_6 A_i_5 A_i_4 A_i_3 A_i_2 A_i_1\n"
                + "2 .25 .5 -.5 -.25 -.25 -.5 .5 .25\n1 .4 -.3 .2 -.1 -.4 .3 -.2 .1\n");
        p1 = Files.writeString(predictions.resolve("p1.loco"),
                "FID_IID A_i_1 A_i_2 A_i_3 A_i_4 A_i_5 A_i_6 A_i_7 A_i_8\n"
                + "1 .31 -.22 .13 -.04 -.31 .22 -.13 .04\n2 .1 .2 .3 .4 -.1 -.2 -.3 -.4\n");
        index = Files.writeString(model.resolve("predictions.list"), FIRST + SECOND);
    }

    private void writeTraits(boolean gaps) throws IOException {
        int[] y1 = {1, 3, 7, 9, 6, 4, 11, 14};
        int[] y2 = {6, 4, 8, 2, 5, 12, 7, 1};
        var table = new StringBuilder("FID\tIID\tY1\tY2\n");
        for (int i : new int[]{3, 5, 2, 8, 7, 1, 6, 4}) {
            table.append("A\ti_").append(i).append('\t')
                    .append(gaps && (i == 1 || i == 3) ? "NA" : Integer.toString(y1[i-1])).append('\t')
                    .append(gaps && (i == 3 || i == 4 || i == 8) ? "NA" : Integer.toString(y2[i-1])).append('\n');
        }
        Files.writeString(phenotype, table);
    }

    private void seal(String missing) throws IOException {
        Files.writeString(model.resolve("regenie-model.json"), """
                {
                  "schema_version":1,"engine":"REGENIE","version":"%s",
                  "trait":"quantitative","binary_coding":"none","rint":false,"missing":"%s",
                  "phenotype_columns":["Y1","Y2"],"covariate_columns":[],"categorical":[],
                  "genome_build":"b37","fit_allele_order":"last",
                  "files_sha256":{
                    "phenotypes.tsv":"%s","predictions.list":"%s",
                    "predictions/p0.loco":"%s","predictions/p1.loco":"%s"
                  }
                }
                """.formatted(RegenieRuntime.VERSION, missing, FollowupSupport.hash(phenotype),
                        FollowupSupport.hash(index), FollowupSupport.hash(p0), FollowupSupport.hash(p1)));
    }

    private Path run(int expected, String name, String columns, String... options) throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", "qt-java", "--genotypes", prefix.toString(),
                "--phenotype-columns", columns, "--allele-order", "last", "--min-mac", "1", "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = RegenieToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        if (expected == 0) {
            assertTrue(Files.isRegularFile(out.resolve("results.tsv")));
        } else {
            for (String product : List.of("results.tsv", "excluded.tsv", "traits.tsv", "work"))
                assertFalse(Files.exists(out.resolve(product)), product);
            // CLI usage errors can be rejected before an output directory is created.
            if (Files.exists(out) || expected == 3) {
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
                assertTrue(Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "")
                        .contains("\"exit_code\":" + expected));
            }
        }
        return out;
    }

    private Path direct(int expected, String name, String missing) throws IOException {
        return run(expected, name, "Y1,Y2", "--phenotypes", phenotype.toString(),
                "--pred-list", index.toString(), "--missing", missing);
    }

    private Path sealed(int expected, String name) throws IOException {
        return run(expected, name, "Y1,Y2", "--model", model.toString(), "--genome-build", "b37");
    }

    private static void checkCounts(Path out, int n1, int n2, int tested, int excluded) throws IOException {
        var lines = Files.readAllLines(out.resolve("traits.tsv"));
        assertEquals(3, lines.size());
        assertEquals(List.of("TRAIT", "N", "TESTED", "EXCLUDED"),
                List.of(lines.get(0).split("\t", -1)).subList(0, 4));
        var counts = new HashMap<String, List<String>>();
        for (String line : lines.subList(1, lines.size())) {
            var fields = List.of(line.split("\t", -1));
            assertNull(counts.put(fields.get(0), fields.subList(1, 4)));
        }
        for (String trait : List.of("Y1", "Y2"))
            assertEquals(List.of(Integer.toString(trait.equals("Y1") ? n1 : n2),
                    Integer.toString(tested), Integer.toString(excluded)), counts.get(trait), trait);
    }

    @Test void mapsReversedListByTraitAndMatchesIndependentSingleTraitRuns() throws IOException {
        Files.writeString(index, SECOND + FIRST);
        Path out = direct(0, "both", "per-trait");
        checkCounts(out, 8, 8, 2, 0);
        var results = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals("TRAIT\t" + FIELDS, results.get(0));
        assertEquals(5, results.size());
        Map<String, String> actual = new HashMap<>();
        for (String line : results.subList(1, results.size())) {
            var fields = line.split("\t", -1);
            assertNull(actual.put(fields[0] + "/" + fields[3], line.substring(line.indexOf('\t') + 1)));
        }
        for (String trait : List.of("Y1", "Y2")) {
            Path prediction = trait.equals("Y1") ? p0 : p1;
            Path single = run(0, trait, trait, "--phenotypes", phenotype.toString(), "--loco", prediction.toString());
            var rows = Files.readAllLines(single.resolve("results.tsv"));
            assertEquals(3, rows.size());
            for (String row : rows.subList(1, rows.size())) {
                String key = trait + "/" + row.split("\t")[2];
                assertEquals(row, actual.remove(key), key);
            }
        }
        assertTrue(actual.isEmpty());
    }

    @ParameterizedTest
    @ValueSource(strings = {"per-trait", "complete"})
    void usesRequestedSamplesAndRestoresFittedMissingPolicy(String missing) throws IOException {
        writeTraits(true);
        seal(missing);
        int n1 = missing.equals("complete") ? 4 : 6;
        int n2 = missing.equals("complete") ? 4 : 5;
        Path out = direct(0, "direct", missing);
        checkCounts(out, n1, n2, 2, 0);
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "TRAIT", "ID", "N", "A1FREQ")) {
            var rows = table.getRecords();
            assertEquals(4, rows.size());
            for (var row : rows) {
                assertEquals(Integer.toString(row.get("TRAIT").equals("Y1") ? n1 : n2), row.get("N"));
                // Complete cases i_2, i_5, i_6 and i_7 carry five copies of BIM A1 at rs1.
                if (missing.equals("complete") && row.get("ID").equals("rs1"))
                    assertEquals(5.0 / 8, Double.parseDouble(row.get("A1FREQ")), 1e-9);
            }
        }
        Path restored = sealed(0, "restored");
        checkCounts(restored, n1, n2, 2, 0);
        assertEquals(Files.readAllLines(out.resolve("results.tsv")), Files.readAllLines(restored.resolve("results.tsv")));
    }

    @Test void distinguishesExcludedVariantForEachTrait() throws IOException {
        Path bed = Path.of(prefix + ".bed");
        byte[] bytes = Files.readAllBytes(bed);
        bytes[3] = bytes[4] = 0;
        Files.write(bed, bytes);
        Path out = direct(0, "monomorphic", "complete");
        checkCounts(out, 8, 8, 1, 1);
        var excluded = Files.readAllLines(out.resolve("excluded.tsv"));
        assertEquals(3, excluded.size());
        assertTrue(excluded.get(0).startsWith("TRAIT\t"));
        for (String trait : List.of("Y1", "Y2"))
            assertTrue(excluded.stream().anyMatch(line -> line.startsWith(trait + "\t") && line.contains("\trs1\t")));
    }

    @Test void rejectsChangedSecondPredictionEvenIfStillNumeric() throws IOException {
        seal("per-trait");
        Files.writeString(p1, Files.readString(p1).replace(" .31 ", " .32 "));
        sealed(2, "modified");
    }

    @Test void rejectsResealedIndexWithSwappedTraitFiles() throws IOException {
        Files.writeString(index, "Y1 predictions/p1.loco\nY2 predictions/p0.loco\n");
        seal("per-trait");
        sealed(2, "swapped");
    }

    @Test void enforcesFittedOrderBuildAndOptions() throws IOException {
        seal("per-trait");
        run(2, "order", "Y2,Y1", "--model", model.toString(), "--genome-build", "b37");
        run(2, "build", "Y1,Y2", "--model", model.toString(), "--genome-build", "b38");
        run(2, "override", "Y1,Y2", "--model", model.toString(), "--genome-build", "b37",
                "--missing", "complete");
        run(2, "mixed", "Y1,Y2", "--model", model.toString(), "--genome-build", "b37",
                "--pred-list", index.toString());
    }

    @Test void absentSecondPredictionSkipsWithoutPartialResults() throws IOException {
        Files.writeString(index, FIRST + "Y2 predictions/missing.loco\n");
        direct(3, "unavailable", "per-trait");
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "Y1 predictions/p1.loco\n", "Y2 predictions/p0.loco\n",
            "y2 predictions/p1.loco\n", "Y2 predictions/p1.loco extra\n", SECOND + FIRST})
    void rejectsIncompleteDuplicateOrMalformedMappings(String tail) throws IOException {
        Files.writeString(index, FIRST + tail);
        direct(2, "invalid", "per-trait");
    }

    @Test void requiresPredictionListAndExplicitMissingPolicyForDirectMultiTrait() throws IOException {
        run(2, "implicit", "Y1,Y2", "--phenotypes", phenotype.toString(), "--pred-list", index.toString());
        run(2, "loco", "Y1,Y2", "--phenotypes", phenotype.toString(), "--loco", p0.toString(),
                "--missing", "per-trait");
        run(2, "mixed", "Y1,Y2", "--phenotypes", phenotype.toString(), "--loco", p0.toString(),
                "--pred-list", index.toString(), "--missing", "complete");
        direct(2, "unknown", "automatic");
    }

    @Test void distinguishesDenseAndSparseProjectionWithMissingOutcomes() throws IOException {
        writeTraits(true);
        var out = direct(0, "projection", "per-trait");
        // Seven in the union, six in Y1. Project zero-padded responses on the shared intercept.
        // rs1 has five nonzero union calls. rs2 has four, so its denominator includes
        // the squared fitted value for i_1. The two squared lengths are 202/49 and 34/7.
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "TRAIT", "BETA", "SE")) {
            var rows = table.getRecords().stream().filter(row -> row.get("TRAIT").equals("Y1")).toList();
            assertEquals(2, rows.size());
            assertEquals(0.27117187302940615, Double.parseDouble(rows.get(0).get("BETA")), 1e-12);
            assertEquals(2.196414095453981, Double.parseDouble(rows.get(0).get("SE")), 1e-12);
            assertEquals(0.09333011148636931, Double.parseDouble(rows.get(1).get("BETA")), 1e-12);
            assertEquals(1.920176369915045, Double.parseDouble(rows.get(1).get("SE")), 1e-12);
        }
    }

    @Test void missingSecondChromosomeRollsBackFirstChromosome() throws IOException {
        Files.writeString(p1, Files.readString(p1).split("\n2 ")[0] + "\n");
        direct(2, "absentChr", "complete");
    }

    @Test void missingLocoForUnobservedOutcomeOnlyIsAllowed() throws IOException {
        writeTraits(true);
        Files.writeString(p0, Files.readString(p0).replace(" .1\n", " NA\n"));
        checkCounts(direct(0, "unobserved", "per-trait"), 6, 5, 2, 0);
        Files.writeString(p0, Files.readString(p0).replace(" -.2 NA", " NA NA"));
        direct(2, "observed", "per-trait");
    }

    @Test void partialMasksCannotRestoreACollinearGenotype() throws IOException {
        writeTraits(true);
        Path cov = dir.resolve("design.txt");
        int[] rs2 = {0, 0, 1, 1, 2, 2, 1, 0};
        var design = new StringBuilder("FID IID X\n");
        for (int i = 0; i < rs2.length; i++)
            design.append("A i_").append(i + 1).append(' ').append(rs2[i]).append('\n');
        Files.writeString(cov, design);
        Path out = run(0, "collinear", "Y1,Y2", "--phenotypes", phenotype.toString(),
                "--pred-list", index.toString(), "--missing", "per-trait",
                "--covariates", cov.toString(), "--covariate-columns", "X");
        checkCounts(out, 6, 5, 1, 1);
        var rejected = Files.readAllLines(out.resolve("excluded.tsv"));
        assertTrue(rejected.contains("Y1\t2\t202\trs2\tNO_RESIDUAL_VARIANCE"));
        assertTrue(rejected.contains("Y2\t2\t202\trs2\tNO_RESIDUAL_VARIANCE"));
    }

    @Test void malformedListTakesPrecedenceOverUnavailableFiles() throws IOException {
        Files.writeString(index, "Y1 absent.loco\n");
        direct(2, "incomplete", "per-trait");
        Files.writeString(index, "Y1 absent.loco\nY2 ./absent.loco\n");
        direct(2, "repeated", "per-trait");
    }

    @Test void threeTraitsWithDistinctMasksAndCategoricalDesign() throws IOException {
        String[] lines = Files.readString(phenotype).split("\n");
        StringBuilder ph = new StringBuilder(lines[0] + " Y3\n");
        StringBuilder cv = new StringBuilder("FID IID site\n");
        for (int i = 1; i < lines.length; i++) {
            ph.append(lines[i]).append(' ').append(i == 1 ? "NA" : Integer.toString(i * i)).append('\n');
            cv.append("A i_").append(i).append(i % 2 == 0 ? " west\n" : " east\n");
        }
        Files.writeString(phenotype, ph);
        Path cov = Files.writeString(dir.resolve("site.txt"), cv);
        Files.writeString(model.resolve("predictions/p2.loco"), Files.readString(p1).replace(".31", ".33"));
        Files.writeString(index, SECOND + "Y3 predictions/p2.loco\n" + FIRST);
        Path out = run(0, "three", "Y3,Y1,Y2", "--phenotypes", phenotype.toString(),
                "--pred-list", index.toString(), "--missing", "per-trait", "--covariates", cov.toString(),
                "--covariate-columns", "site", "--categorical", "site", "--rint", "true");
        assertEquals(List.of("TRAIT\tN\tTESTED\tEXCLUDED", "Y3\t7\t2\t0", "Y1\t8\t2\t0", "Y2\t8\t2\t0"),
                Files.readAllLines(out.resolve("traits.tsv")));
    }
}
