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

class RegenieFiveJointTest {
    private static final String BIN = "LE_0.005";
    private static final String HEADER = "genome_build chrom pos ref alt gene transcript consequence "
            + "SIFT_pred Polyphen2_HDIV_pred Polyphen2_HVAR_pred LRT_pred MutationTaster_pred aaf alt_count\n";
    private static final String CALLS =
            "GRCh38 1 103 G C G TG missense_variant 1 0 0 0 0 0.005 5\n"
          + "GRCh38 1 104 A G G TG missense_variant 0 0 0 0 0 0.006 6\n"
          + "GRCh38 1 101 C A G TG stop_gained . . . . . 0.001 1\n"
          + "GRCh38 1 102 G T G TG missense_variant 1 1 1 1 1 0.002 2\n";
    @TempDir Path dir;
    private Path prefix, trait, loco;

    @BeforeEach void panel() throws IOException {
        prefix = dir.resolve("cohort");
        var fam = new StringBuilder();
        var phenotypes = new StringBuilder("FID IID Y\n");
        int[] y = {1, 3, 7, 9, 6, 4, 11, 14};
        for (int i = 0; i < y.length; i++) {
            fam.append("F s").append(i).append(" 0 0 1 -9\n");
            phenotypes.append("F s").append(i).append(' ').append(y[i]).append('\n');
        }
        Files.writeString(Path.of(prefix + ".fam"), fam);
        trait = Files.writeString(dir.resolve("trait.tsv"), phenotypes);
        loco = Files.writeString(dir.resolve("offset.loco"),
                "FID_IID F_s7 F_s6 F_s5 F_s4 F_s3 F_s2 F_s1 F_s0\n1 .4 -.3 .2 -.1 -.4 .3 -.2 .1\n");
        Files.writeString(Path.of(prefix + ".bim"),
                "1 a 0 101 A C\n1 b 0 102 T G\n1 c 0 103 C G\n1 d 0 104 G A\n");
        // a,b,c match RegenieVcTest. The analysis singleton d has stratum count 6.
        // a=10000000, b=21000001, c=11010010, d=00001000.
        Files.write(Path.of(prefix + ".bed"), new byte[] {0x6c, 0x1b, 1, (byte) 0xfe, (byte) 0xff,
                (byte) 0xf8, (byte) 0xbf, (byte) 0xba, (byte) 0xef, (byte) 0xff, (byte) 0xfe});
    }

    private Path votes(String rows, boolean strict) throws IOException {
        Path input = Files.writeString(dir.resolve("calls.tsv"), (HEADER + rows).replace(' ', '\t'));
        Path out = dir.resolve("votes");
        var args = new ArrayList<>(List.of("five", "--input", input.toString(), "--build", "GRCh38",
                "--profile", strict ? "p127-meta" : "p152-methods", "--calls", "binary", "--out", out.toString()));
        if (strict) args.addAll(List.of("--p127-all", "zero"));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(0, MissenseVotes.run(args.toArray(String[]::new), stream, stream), () -> log.toString(UTF_8));
        }
        return out;
    }

    private Path run(Path votes, boolean joint, int code, String bin, String... options) throws IOException {
        Path out = dir.resolve("run-" + UUID.randomUUID());
        var args = new ArrayList<>(List.of("--method", joint ? "rgc-java" : "vc-java", "--five-votes", votes.toString(),
                "--genotypes", prefix.toString(), "--phenotypes", trait.toString(), "--phenotype-columns", "Y",
                "--loco", loco.toString(), "--min-mac", "1", "--out", out.toString()));
        if (bin != null) args.addAll(List.of("--five-vc-bin", bin));
        args.addAll(List.of(options));
        if (!args.contains("--allele-order")) args.addAll(List.of("--allele-order", "last"));
        if (!args.contains("--genome-build")) args.addAll(List.of("--genome-build", "b38"));
        if (!joint) args.addAll(List.of("--vc-tests", "skat,acatv,skato-acat"));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(code, RegenieToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8) + " " + args);
        }
        assertEquals(code == 0, Files.isRegularFile(out.resolve("results.tsv")));
        if (code != 0) {
            assertTrue(log.toString(UTF_8).contains(code == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
            for (String p : List.of("membership.tsv", "columns.tsv", "components.tsv", "five-join.tsv",
                    "variance/results.tsv", "burden/results.tsv"))
                assertFalse(Files.exists(out.resolve(p)), p);
        }
        return out;
    }

    private static Map<String,List<String>> members(Path path) throws IOException {
        var byId = new LinkedHashMap<String,List<String>>();
        try (var rows = AnalysisFileSupport.open(path.resolve("membership.tsv"), "ID", "VARIANT", "CATEGORY")) {
            for (var row : rows)
                byId.computeIfAbsent(row.get("ID"), k -> new ArrayList<>()).add(row.get("VARIANT"));
        }
        return byId;
    }

    private static Map<String,Double> scores(Path path) throws IOException {
        var scores = new HashMap<String,Double>();
        try (var rows = AnalysisFileSupport.open(path.resolve("results.tsv"), "ID", "TEST", "LOG10P")) {
            for (var row : rows) {
                double score = Double.parseDouble(row.get("LOG10P"));
                assertTrue(Double.isFinite(score));
                assertNull(scores.put(row.get("ID") + ":" + row.get("TEST"), score));
            }
        }
        assertFalse(scores.isEmpty());
        return scores;
    }

    @Test void sourceMembershipSurvivesDifferentCompleteSampleFrequencies() throws IOException {
        Path vc = run(votes(CALLS, false), false, 0, BIN, "--five-masks", "all,five", "--vc-mac-thr", "0");
        assertEquals(Map.of("G.all.LE_0.005", List.of("b", "c"), "G.five.LE_0.005", List.of("b")), members(vc));
        try (var rows = AnalysisFileSupport.open(vc.resolve("membership.tsv"), "VARIANT", "CATEGORY", "AAF", "ROLE")) {
            for (var row : rows) {
                assertEquals(row.get("VARIANT").equals("b") ? "FIVE" : "SOME", row.get("CATEGORY"));
                assertEquals(0.25, Double.parseDouble(row.get("AAF")), 1e-12);
                assertEquals("SINGLE_SITE", row.get("ROLE"));
            }
        }
    }

    @Test void collapsedVariantsMatchKnownMaxBurdenStatistic() throws IOException {
        Path vc = run(votes(CALLS, false), false, 0, BIN, "--five-masks", "plof_any", "--vc-mac-thr", "4");
        assertEquals(Map.of("G.plof_any.LE_0.005", List.of("a", "b", "c")), members(vc));
        var tests = new HashSet<String>();
        try (var rows = AnalysisFileSupport.open(vc.resolve("results.tsv"), "TEST", "CHISQ")) {
            for (var row : rows) {
                assertTrue(tests.add(row.get("TEST")));
                // Max dosage 21010011 with the quantitative fixture from RegenieVcTest.
                assertEquals(0.013179518656497987, Double.parseDouble(row.get("CHISQ")), 1e-9);
            }
        }
        assertEquals(Set.of("ADD-SKAT", "ADD-ACATV", "ADD-SKATO-ACAT"), tests);
    }

    @Test void jointUsesCorrectBitStrideAndOnlyOneVcBin() throws IOException {
        Path votes = votes(CALLS, false);
        String masks = "any,plof_five,five";
        Path vc = run(votes, false, 0, BIN, "--five-masks", masks, "--vc-mac-thr", "0");
        Path joint = run(votes, true, 0, BIN, "--five-masks", masks, "--vc-mac-thr", "0",
                "--five-bins", "SINGLETON,LE_0.001,LE_0.005,LE_0.01");
        Path variance = joint.resolve("variance");
        assertEquals(Map.of("G.any.LE_0.005", List.of("b", "c"), "G.five.LE_0.005", List.of("b"),
                "G.plof_five.LE_0.005", List.of("a", "b")), members(variance));
        assertEquals(members(vc), members(variance));
        assertEquals(scores(vc), scores(variance));
        var burden = members(joint.resolve("burden"));
        assertEquals(List.of("a"), burden.get("G.plof_five.SINGLETON"));
        assertEquals(List.of("a"), burden.get("G.plof_five.LE_0.001"));
        assertEquals(List.of("b", "c"), burden.get("G.any.LE_0.01"));
        assertFalse(burden.containsKey("G.five.SINGLETON"));
        assertTrue(scores(joint).containsKey("G:GENE_P"));
        String warning = Files.readString(joint.resolve("WARNINGS.md"));
        assertTrue(warning.contains("RANK REDUCTION") && warning.contains("--sbat-verbose"), warning);
        Map<String,Set<String>> sources = new HashMap<>();
        try (var rows = AnalysisFileSupport.open(joint.resolve("components.tsv"), "TEST", "GROUP", "SOURCE")) {
            for (var row : rows) if (row.get("GROUP").equals("ALL"))
                assertTrue(sources.computeIfAbsent(row.get("TEST"), k -> new HashSet<>()).add(row.get("SOURCE")));
        }
        assertEquals(members(variance).keySet(), sources.get("ACATV-ACAT"));
        assertEquals(members(variance).keySet(), sources.get("SKATO-ACAT"));
        assertEquals(burden.keySet(), sources.get("BURDEN-ACAT"));
        assertEquals(Set.of("BURDEN-ACAT", "ACATV-ACAT", "SKATO-ACAT", "SBAT"), sources.get("GENE_P"));
    }

    @Test void strictBoundaryExcludesExactEqualityOnlyFromStrictBin() throws IOException {
        Path votes = votes(CALLS, true);
        Path out = run(votes, true, 0, "LT_0.005", "--five-masks", "any",
                "--five-bins", "LT_0.005,LT_0.01");
        assertEquals(Map.of("G.any.LT_0.005", List.of("b")), members(out.resolve("variance")));
        assertEquals(List.of("b", "c"), members(out.resolve("burden")).get("G.any.LT_0.01"));
    }

    @Test void onlyRequestedMembershipsMustBeResolved() throws IOException {
        Path votes = votes(CALLS.replace("1 1 1 1 1", "1 1 1 1 ."), false);
        run(votes, false, 2, BIN, "--five-masks", "five");
        run(votes, true, 2, BIN, "--five-masks", "five");
        Path vc = run(votes, false, 0, BIN, "--five-masks", "any");
        assertEquals(Map.of("G.any.LE_0.005", List.of("b", "c")), members(vc));
    }

    @Test void standaloneDoesNotRequireUnselectedSingletonCount() throws IOException {
        Path votes = votes(CALLS.replace("0.002 2", "0.002 ."), false);
        Path vc = run(votes, false, 0, BIN, "--five-masks", "five");
        assertEquals(Map.of("G.five.LE_0.005", List.of("b")), members(vc));
        run(votes, true, 2, BIN, "--five-masks", "five", "--five-bins", "LE_0.005,SINGLETON");
    }

    @Test void requireOneNumericSourceBinAndConsistentJointSelection() throws IOException {
        Path votes = votes(CALLS, false);
        for (boolean joint : List.of(false, true)) {
            run(votes, joint, 2, null);
            for (String bin : List.of("SINGLETON", "0.005", "LT_0.005", "LE_0.005,LE_0.01"))
                run(votes, joint, 2, bin);
        }
        run(votes, false, 2, BIN, "--five-bins", BIN);
        run(votes, true, 2, BIN, "--five-bins", "SINGLETON,LE_0.01");
    }

    @Test void rejectRebinningAndNondefaultCoding() throws IOException {
        Path votes = votes(CALLS, false);
        for (boolean joint : List.of(false, true)) {
            run(votes, joint, 2, BIN, "--vc-max-aaf", "0.005");
            run(votes, joint, 2, BIN, "--aaf-bins", "0.005");
            run(votes, joint, 2, BIN, "--mask-rule", "sum");
            run(votes, joint, 2, BIN, "--test", "dominant");
        }
    }

    @Test void rejectMismatchedAllelesOrAssembly() throws IOException {
        Path votes = votes(CALLS, false);
        run(votes, false, 2, BIN, "--allele-order", "first");
        run(votes, true, 2, BIN, "--genome-build", "b37");
        Path bim = Path.of(prefix + ".bim");
        Files.writeString(bim, Files.readString(bim).replace("102 T G", "102 G T"));
        run(votes, true, 2, BIN, "--five-masks", "five");
    }

    @Test void skipMissingOrRejectChangedVoteArtifact() throws IOException {
        run(dir.resolve("missing"), false, 3, BIN);
        Path votes = votes(CALLS, false);
        Files.writeString(votes.resolve("counts.tsv"), "changed\n");
        run(votes, true, 2, BIN);
    }
}
