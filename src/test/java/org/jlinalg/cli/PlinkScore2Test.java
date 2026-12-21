/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.UUID;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkScore2Test {
    @TempDir Path dir;
    private Path prefix, weights;
    private static final String FAM = "F p 0 0 1 1\nF q 0 0 2 2\nF c p q 2 1\nG p 0 0 1 2\nH m 0 0 2 2\n";
    private static final String A = "1 rsA 10 A G 2\n";
    private static final String B = "1 rsB 20 T G -1.5\n";

    @BeforeEach void panel() throws IOException {
        prefix = dir.resolve("study");
        Files.writeString(Path.of(prefix + ".fam"), FAM);
        Files.writeString(Path.of(prefix + ".bim"),
                "1 rsA 0 10 A G\n1 rsB 0 20 G T\n1 dup 0 30 G T\n1 dup 0 31 A C\n"
                + "1 rsC 0 40 C T\n1 rsD 0 50 A G\n");
        // Five samples, two bytes per marker. Only the child has a call at rsD.
        // Named A at rsA: 2,0,2,1,NA. Named T at rsB: 1,2,NA,2,NA.
        Files.write(Path.of(prefix + ".bed"), new byte[] {
                0x6c, 0x1b, 1, (byte) 0x8c, 1, (byte) 0xde, 1, 0, 0, 0, 0, 0, 0, 0x45, 1
        });
        weights = Files.writeString(dir.resolve("weights.txt"), B + A);
    }

    private Path invoke(int expected, String... options) throws Exception {
        Path out = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--task", "score2", "--bfile", prefix.toString(),
                "--out", out.toString(), "--no-log", "--no-config"));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log.toString(UTF_8));
            assertFalse(Files.exists(out.resolve("scores.tsv")));
            if (expected == 3) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
        }
        return out;
    }

    private Path single(int expected, String... extra) throws Exception {
        var options = new ArrayList<>(List.of("--small-sample", "true", "--weights", weights.toString()));
        options.addAll(List.of(extra));
        return invoke(expected, options.toArray(String[]::new));
    }

    private static Map<String, Map<String,String>> scores(Path out) throws IOException {
        var rows = new LinkedHashMap<String, Map<String,String>>();
        try (var table = PhmTables.open(out.resolve("scores.tsv"))) {
            assertEquals(List.of("FID", "IID", "PHENO1", "ALLELE_CT", "NAMED_ALLELE_DOSAGE_SUM",
                    "SCORE1_SUM", "status"), table.getHeaderNames());
            for (var row : table) {
                assertTrue(row.isConsistent());
                assertFalse(row.get("status").isBlank());
                assertNull(rows.put(row.get("FID") + "/" + row.get("IID"), row.toMap()));
            }
        }
        return rows;
    }

    private static void check(Map<String,String> row, int pheno, int observed, int named, double sum) {
        assertNotNull(row);
        assertEquals(pheno, Double.parseDouble(row.get("PHENO1")), 0);
        assertEquals(observed, Integer.parseInt(row.get("ALLELE_CT")));
        assertEquals(named, Double.parseDouble(row.get("NAMED_ALLELE_DOSAGE_SUM")), 0);
        assertEquals(sum, Double.parseDouble(row.get("SCORE1_SUM")), 1e-10);
    }

    private static List<String> statuses(Path out) throws IOException {
        try (var table = PhmTables.open(out.resolve("variants.tsv"), "ID", "status")) {
            return table.getRecords().stream().map(r -> r.get("ID") + "/" + r.get("status")).sorted().toList();
        }
    }

    @Test void sumsIncludeImputationButBothCountsExcludeIt() throws Exception {
        var rows = scores(single(0));
        assertEquals(List.of("F/p", "F/q", "F/c", "G/p", "H/m"), List.copyOf(rows.keySet()));
        // Called founders give E[A]=1, E[T]=5/3. Including the child would change E[A].
        check(rows.get("F/p"), 1, 4, 3, 2.5);
        check(rows.get("F/q"), 2, 4, 2, -3);
        check(rows.get("F/c"), 1, 2, 2, 1.5);
        check(rows.get("G/p"), 2, 4, 3, -1);
        check(rows.get("H/m"), 2, 0, 0, -0.5);
    }

    @Test void plainAndPrsCsLayoutsGiveTheSameScores() throws Exception {
        var expected = scores(single(0, "--layout", "prs-cs"));
        Files.writeString(weights, "rsA A 2\nrsB T -1.5\n");
        assertEquals(expected, scores(single(0, "--layout", "plain")));
    }

    @Test void keepFiltersOnBothIdsBeforeEstimatingFrequenciesAndPreservesFamOrder() throws Exception {
        Path keep = Files.writeString(dir.resolve("keep"), "H m\nG p\nF c\nF p\n");
        var rows = scores(single(0, "--keep", keep.toString()));
        assertEquals(List.of("F/p", "F/c", "G/p", "H/m"), List.copyOf(rows.keySet()));
        // Among retained founders both mean dosages equal 1.5.
        check(rows.get("F/c"), 1, 2, 2, 1.75);
        check(rows.get("H/m"), 2, 0, 0, .75);
        Files.writeString(keep, "G p\nH m\n");
        assertEquals(List.of("G/p", "H/m"), List.copyOf(scores(single(0, "--keep", keep.toString())).keySet()));
    }

    @Test void noFounderCallsUseOneCopyWithoutCountingItAsObserved() throws Exception {
        Files.writeString(weights, "1 rsD 50 A G 3\n");
        var rows = scores(single(0));
        check(rows.get("F/p"), 1, 0, 0, 3);
        check(rows.get("F/c"), 1, 2, 2, 6);
    }

    @Test void phenotypeOverrideCannotRelabelTheBedRowsOrChangePedigrees() throws Exception {
        Path fam = Files.writeString(dir.resolve("override.fam"), FAM.replace("F p 0 0 1 1", "F p 0 0 1 2"));
        check(scores(single(0, "--fam", fam.toString())).get("F/p"), 2, 4, 3, 2.5);
        for (String bad : List.of(FAM.replace("F p 0 0 1 1\nF q 0 0 2 2", "F q 0 0 2 2\nF p 0 0 1 1"),
                FAM.replace("F c p q", "F c 0 0"), FAM.replace("G p 0 0 1", "G p 0 0 2"),
                FAM.replace("H m 0 0 2 2\n", ""))) {
            Files.writeString(fam, bad);
            single(2, "--fam", fam.toString());
        }
    }

    @Test void repeatedBimIdsAreExcludedEvenWhenOnlyOneCopyHasTheNamedAllele() throws Exception {
        Files.writeString(weights, "1 dup 30 G T 50\n1 rsC 40 A T 60\n1 missing 70 G T 70\n" + A);
        Path out = single(0);
        check(scores(out).get("F/p"), 1, 2, 2, 4);
        assertEquals(List.of("dup/DUPLICATE_BIM", "missing/ABSENT", "rsA/SCORED", "rsC/ALLELE_MISMATCH"),
                statuses(out));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void relativePartsUseTheFirstWeightInManifestOrder() throws Exception {
        Path folder = Files.createDirectory(dir.resolve("parts"));
        Files.writeString(folder.resolve("last.txt"), A + B);
        Files.writeString(folder.resolve("first.txt"), "1 rsA 10 A G 7\n");
        Path parts = Files.writeString(folder.resolve("plan.tsv"), "weights\nfirst.txt\nlast.txt\n");
        Path out = invoke(0, "--small-sample", "true", "--parts", parts.toString());
        check(scores(out).get("F/p"), 1, 4, 3, 12.5);
        assertEquals(List.of("rsA/DUPLICATE_WEIGHT", "rsA/SCORED", "rsB/SCORED"), statuses(out));
        Files.writeString(parts, "weights\nlast.txt\nfirst.txt\n");
        check(scores(invoke(0, "--small-sample", "true", "--parts", parts.toString())).get("F/p"),
                1, 4, 3, 2.5);
        invoke(2, "--small-sample", "true", "--parts", parts.toString(), "--layout", "plain");
        single(2, "--parts", parts.toString());
    }

    @Test void duplicateWeightsAndInvalidEffectsFailInSingleFileMode() throws Exception {
        for (String invalid : List.of(A + A, A + "1 rsB 20 T G NaN\n", A + "1 rsB 20 T G Infinity\n",
                A + "1 rsB 20 T G\n")) {
            Files.writeString(weights, invalid);
            single(2);
        }
        Files.writeString(weights, "rsA A 2\nrsA A 3\n");
        single(2, "--layout", "plain");
    }

    @Test void noRetainedSamplesNoUsableWeightsAndMissingInputsSkip() throws Exception {
        Path keep = Files.writeString(dir.resolve("keep"), "Z p\n");
        single(3, "--keep", keep.toString());
        single(3, "--fam", dir.resolve("absent.fam").toString());
        Files.writeString(weights, "1 missing 70 G T 1\n1 dup 30 G T 2\n1 rsC 40 A T 3\n");
        single(3);
        weights = dir.resolve("absent.txt");
        single(3);
    }

    @Test void smallCohortRequiresAnExplicitChoice() throws Exception {
        invoke(2, "--weights", weights.toString());
    }
}
