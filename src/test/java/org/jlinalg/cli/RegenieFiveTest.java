/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class RegenieFiveTest {
    @TempDir Path dir;
    private Path prefix, bim, phenotype, loco;
    private static final String BIM = "1 p 0 101 A C\n1 b 0 102 G A\n1 c 0 103 C G\n1 d 0 104 G T\n";
    private static final String HEADER = "genome_build chrom pos ref alt gene transcript consequence "
            + "SIFT_pred Polyphen2_HDIV_pred Polyphen2_HVAR_pred LRT_pred MutationTaster_pred aaf alt_count\n";
    // Deliberately different record order from the BIM. The AAF denominator is 1,000.
    private static final String ROWS =
            "GRCh38 1 103 G C G TG missense_variant 0 1 0 0 0 0.005 5\n"
          + "GRCh38 1 101 C A G TG stop_gained . . . . . 0.001 1\n"
          + "GRCh38 1 104 T G G TG missense_variant 0 0 0 0 0 0.006 6\n"
          + "GRCh38 1 102 A G G TG missense_variant 1 1 1 1 1 0.002 2\n";

    @BeforeEach void panel() throws IOException {
        prefix = dir.resolve("panel");
        bim = Files.writeString(Path.of(prefix + ".bim"), BIM);
        int n = 500;
        var samples = new StringBuilder();
        var traits = new StringBuilder("FID IID QT BT\n");
        var ids = new StringBuilder("FID_IID");
        for (int i = 0; i < n; i++) {
            String id = "s" + i;
            samples.append("F ").append(id).append(" 0 0 1 -9\n");
            traits.append("F ").append(id).append(' ').append(i + 1).append(' ').append(1 - i % 2).append('\n');
            ids.append(" F_").append(id);
        }
        Files.writeString(Path.of(prefix + ".fam"), samples);
        phenotype = Files.writeString(dir.resolve("traits.txt"), traits);
        loco = Files.writeString(dir.resolve("predictions.loco"), ids + "\n1" + " 0".repeat(n) + "\n");
        // Sample index 4 is a shared carrier of b and c, counted once by max.
        int[][] carriers = {{0}, {2, 4}, {4, 5, 6, 7, 8}, {10, 11, 12, 13, 14, 15}};
        byte[] bed = new byte[3 + carriers.length * (n / 4)];
        bed[0] = 0x6c;
        bed[1] = 0x1b;
        bed[2] = 1;
        Arrays.fill(bed, 3, bed.length, (byte) 0xff);
        for (int j = 0; j < carriers.length; j++)
            for (int i : carriers[j])
                bed[3 + j * (n / 4) + i / 4] &= (byte) ~(1 << (2 * (i % 4)));
        Files.write(Path.of(prefix + ".bed"), bed);
    }

    private Path votes(String rows, boolean strict) throws IOException {
        Path input = Files.writeString(dir.resolve(UUID.randomUUID() + ".tsv"), (HEADER + rows).replace(' ', '\t'));
        Path dest = dir.resolve("votes-" + UUID.randomUUID());
        var args = new ArrayList<>(List.of("five", "--input", input.toString(), "--build", "GRCh38",
                "--profile", strict ? "p127-meta" : "p152-methods", "--calls", "binary", "--out", dest.toString()));
        if (strict) args.addAll(List.of("--p127-all", "zero"));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(0, MissenseVotes.run(args.toArray(String[]::new), stream, stream), () -> log.toString(UTF_8));
        }
        return dest;
    }

    private Path run(Path votes, int expected, boolean binary, String... extra) throws IOException {
        Path out = dir.resolve("results-" + UUID.randomUUID());
        var args = new ArrayList<>(List.of("--method", binary ? "bt-burden-java" : "burden-java",
                "--five-votes", votes.toString(), "--genotypes", prefix.toString(),
                "--phenotypes", phenotype.toString(), "--phenotype-columns", binary ? "BT" : "QT",
                "--loco", loco.toString(), "--mask-rule", "max", "--min-mac", "1", "--out", out.toString()));
        var options = List.of(extra);
        if (!options.contains("--genome-build")) args.addAll(List.of("--genome-build", "b38"));
        if (!options.contains("--allele-order")) args.addAll(List.of("--allele-order", "last"));
        args.addAll(options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, RegenieToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8) + " " + args);
        }
        for (String name : List.of("results.tsv", "membership.tsv", "sites.tsv", "excluded.tsv"))
            assertEquals(expected == 0, Files.exists(out.resolve(name)), name);
        if (expected != 0)
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
        return out;
    }

    private static Map<String,Set<String>> members(Path dir) throws IOException {
        var groups = new HashMap<String,Set<String>>();
        try (var table = AnalysisFileSupport.open(dir.resolve("membership.tsv"), "ID", "VARIANT", "ORIGIN")) {
            for (var row : table) {
                assertEquals("fixed", row.get("ORIGIN"));
                assertTrue(groups.computeIfAbsent(row.get("ID"), k -> new HashSet<>()).add(row.get("VARIANT")));
            }
        }
        return groups;
    }

    private static Map<String,Map<String,String>> results(Path dir) throws IOException {
        var found = new HashMap<String,Map<String,String>>();
        try (var table = AnalysisFileSupport.open(dir.resolve("results.tsv"), "ID", "N", "A1FREQ", "BETA")) {
            for (var row : table) {
                assertEquals("500", row.get("N"));
                assertTrue(Double.isFinite(Double.parseDouble(row.get("BETA"))));
                assertNull(found.put(row.get("ID"), row.toMap()));
            }
        }
        return found;
    }

    @Test void overlappingMasksUseOriginalBinsAndMaxDosage() throws IOException {
        Path out = run(votes(ROWS, false), 0, false);
        var groups = members(out);
        assertEquals(Set.of("b"), groups.get("G.five.LE_0.01"));
        assertEquals(Set.of("b", "c"), groups.get("G.any.LE_0.005"));
        assertEquals(Set.of("b", "c", "d"), groups.get("G.all.LE_0.01"));
        assertEquals(Set.of("p", "b"), groups.get("G.plof_five.LE_0.005"));
        assertEquals(Set.of("p", "b", "c"), groups.get("G.plof_any.LE_0.005"));
        assertEquals(Set.of("p"), groups.get("G.plof.LE_0.001"));
        assertEquals(Set.of("p"), groups.get("G.plof_all.SINGLETON"));
        // A singleton above a literal cutoff must not be carried into the fixed bin.
        assertFalse(groups.containsKey("G.plof.LE_0.0001"));
        var scores = results(out);
        assertEquals(groups.keySet(), scores.keySet());
        assertEquals(.006, Double.parseDouble(scores.get("G.any.LE_0.005").get("A1FREQ")), 1e-12);
        assertEquals(.013, Double.parseDouble(scores.get("G.plof_all.LE_0.01").get("A1FREQ")), 1e-12);
    }

    @Test void binarySubsetCountsCasesAndControls() throws IOException {
        Path out = run(votes(ROWS, false), 0, true, "--five-masks", "five", "--five-bins", "LE_0.01");
        String id = "G.five.LE_0.01";
        assertEquals(Map.of(id, Set.of("b")), members(out));
        var scores = results(out);
        assertEquals(Set.of(id), scores.keySet());
        var row = scores.get(id);
        assertEquals("250", row.get("N_CASES"));
        assertEquals("250", row.get("N_CONTROLS"));
        assertEquals(.004, Double.parseDouble(row.get("A1FREQ_CASES")), 1e-12);
        assertEquals(0, Double.parseDouble(row.get("A1FREQ_CONTROLS")), 1e-12);
    }

    @Test void strictFrequencyAndZeroOnlyPolicySurviveTransfer() throws IOException {
        Path out = run(votes(ROWS, true), 0, false, "--five-masks", "any,all", "--five-bins", "LT_0.005,LT_0.01");
        assertEquals(Map.of("G.any.LT_0.005", Set.of("b"), "G.any.LT_0.01", Set.of("b", "c"),
                "G.all.LT_0.01", Set.of("d")), members(out));
    }

    @Test void sameAlleleCanBelongToDifferentGeneSets() throws IOException {
        String shared = ROWS + "GRCh38 1 102 A G H TH stop_gained . . . . . 0.002 2\n";
        Path out = run(votes(shared, false), 0, false, "--five-masks", "plof,five", "--five-bins", "LE_0.01");
        assertEquals(Map.of("G.plof.LE_0.01", Set.of("p"), "G.five.LE_0.01", Set.of("b"),
                "H.plof.LE_0.01", Set.of("b")), members(out));
    }

    @Test void unknownMattersOnlyForRequestedMemberships() throws IOException {
        Path votes = votes(ROWS.replace("1 1 1 1 1", "1 1 1 1 ."), false);
        run(votes, 2, false, "--five-masks", "five", "--five-bins", "LE_0.01");
        Path out = run(votes, 0, false, "--five-masks", "any", "--five-bins", "LE_0.01");
        assertEquals(Map.of("G.any.LE_0.01", Set.of("b", "c")), members(out));
    }

    @Test void unresolvedFrequencyDoesNotInvalidateCountOnlySingletons() throws IOException {
        Path votes = votes(ROWS.replace("0.001 1", ". 1"), false);
        run(votes, 2, true, "--five-masks", "plof", "--five-bins", "LE_0.01");
        Path out = run(votes, 0, false, "--five-masks", "plof", "--five-bins", "SINGLETON");
        assertEquals(Map.of("G.plof.SINGLETON", Set.of("p")), members(out));
    }

    @Test void rejectWrongAssemblyAndAlleleOrientation() throws IOException {
        Path votes = votes(ROWS, false);
        run(votes, 2, false, "--genome-build", "b37");
        run(votes, 2, false, "--allele-order", "first");
        Files.writeString(bim, BIM.replace("102 G A", "102 A G"));
        run(votes, 2, true);
        Files.writeString(bim, BIM.replace("102 G A", "105 G A"));
        run(votes, 2, false);
    }

    @Test void rejectDuplicateAlleleEvenWithDifferentBimIds() throws IOException {
        Files.writeString(bim, BIM.replace("104 G T", "102 G A"));
        run(votes(ROWS, false), 2, false, "--five-masks", "five", "--five-bins", "LE_0.01");
    }

    @Test void rejectUnknownOrRepeatedSelectorsAndIndependentBins() throws IOException {
        Path votes = votes(ROWS, false);
        run(votes, 2, false, "--five-masks", "five,any,five");
        run(votes, 2, false, "--five-masks", "five,edge");
        run(votes, 2, false, "--five-bins", "LT_0.01");
        run(votes, 2, false, "--five-bins", "LE_0.01,LE_0.01");
        run(votes, 2, false, "--aaf-bins", "0.01");
    }

    @Test void skipUnavailableDirectoryAndFailEditedMemberships() throws IOException {
        run(dir.resolve("unavailable"), 3, false);
        Path votes = votes(ROWS, false);
        Path memberships = votes.resolve("memberships.tsv");
        String before = Files.readString(memberships);
        String after = before.replaceFirst("\tTG\t", "\tCHANGED\t");
        assertNotEquals(before, after);
        Files.writeString(memberships, after);
        run(votes, 2, false);
    }
}
