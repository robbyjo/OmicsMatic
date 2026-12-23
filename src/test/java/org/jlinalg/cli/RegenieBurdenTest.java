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
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieBurdenTest {
    @TempDir Path dir;
    private Path prefix, phenotype, loco, annotations, sets, masks;

    @BeforeEach void fixture() throws IOException {
        prefix = dir.resolve("four variants");
        var fam = new StringBuilder();
        var trait = new StringBuilder("FID IID Y\n");
        int[] y = {1, 3, 7, 9, 6, 4, 11, 14};
        for (int i = 0; i < y.length; i++) {
            fam.append("F s").append(i).append(" 0 0 1 -9\n");
            trait.append("F s").append(i).append(' ').append(y[i]).append('\n');
        }
        Files.writeString(Path.of(prefix + ".fam"), fam);
        phenotype = Files.writeString(dir.resolve("trait.tsv"), trait);
        loco = Files.writeString(dir.resolve("fit.loco"),
                "FID_IID F_s7 F_s6 F_s5 F_s4 F_s3 F_s2 F_s1 F_s0\n1 .4 -.3 .2 -.1 -.4 .3 -.2 .1\n");
        Files.writeString(Path.of(prefix + ".bim"),
                "1 a 0 101 A C\n1 b 0 102 T G\n1 c 0 103 C G\n1 d 0 104 G A\n");
        // BIM first-allele dosages in FAM order: a=10000000, b=21000001, c=11010010, d=12222222.
        Files.write(Path.of(prefix + ".bed"), new byte[] {0x6c, 0x1b, 1,
                (byte) 0xfe, (byte) 0xff, (byte) 0xf8, (byte) 0xbf, (byte) 0xba, (byte) 0xef, 2, 0});
        sets = Files.writeString(dir.resolve("set.txt"), "G 1 77 c,b,a,d\n");
        annotations = Files.writeString(dir.resolve("anno.txt"), "a G lof\nb G mis\nc G mis\nd G high\n");
        masks = Files.writeString(dir.resolve("mask.txt"), "M lof,mis\nH high\n");
    }

    private Path run(int expected, String name, String rule, String bins, int mac, String... extra)
            throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", "burden-java", "--genotypes", prefix.toString(),
                "--phenotypes", phenotype.toString(), "--phenotype-columns", "Y", "--loco", loco.toString(),
                "--allele-order", "last", "--annotations", annotations.toString(), "--masks", masks.toString(),
                "--set-list", sets.toString(), "--mask-rule", rule, "--aaf-bins", bins,
                "--min-mac", Integer.toString(mac), "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = RegenieToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        for (String file : List.of("results.tsv", "membership.tsv", "excluded.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(file)), file);
        if (expected != 0) {
            String message = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(message));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(message));
        }
        return out;
    }

    private static Map<String,Map<String,String>> results(Path out) throws IOException {
        var rows = new LinkedHashMap<String,Map<String,String>>();
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "CHROM", "GENPOS", "ID",
                "ALLELE0", "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P")) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                assertEquals("1", row.get("CHROM"));
                assertEquals("77", row.get("GENPOS"));
                assertEquals("ref", row.get("ALLELE0"));
                assertEquals(row.get("ID").substring(2), row.get("ALLELE1"));
                assertNull(rows.put(row.get("ID"), row.toMap()));
            }
        }
        return rows;
    }

    // Independent intercept-only expectations. For centered dosage g and centered trait y, let
    // r = y - sqrt(130.875/7) * LOCO. Then beta = g'r/g'g and SE² = r'r/(7*g'g).
    private static void check(Map<String,String> row, String model, int n, double frequency,
                              double beta, double se) {
        assertNotNull(row);
        assertEquals(model, row.get("TEST"));
        assertEquals(n, Integer.parseInt(row.get("N")));
        assertEquals(frequency, Double.parseDouble(row.get("A1FREQ")), 1e-12);
        assertEquals(beta, Double.parseDouble(row.get("BETA")), 1e-9);
        assertEquals(se, Double.parseDouble(row.get("SE")), 1e-9);
        assertEquals(beta * beta / (se * se), Double.parseDouble(row.get("CHISQ")), 1e-9);
    }

    @Test void usesInclusiveAltFrequencyAndPreservesSetPosition() throws IOException {
        var rows = results(run(0, "max", "max", "0.125,0.25,1", 1));
        assertEquals(Set.of("G.M.singleton", "G.M.0.125", "G.M.0.25", "G.M.all", "G.H.all"), rows.keySet());
        // Site d has MAC 1 but ALT count 15. It must never enter the singleton or low-AAF masks.
        check(rows.get("G.H.all"), "ADD", 8, 15/16.0, 7.208449908384055, 4.742666440993934);
        for (String id : List.of("G.M.singleton", "G.M.0.125"))
            check(rows.get(id), "ADD", 8, 1/16.0, -7.208449908384055, 4.742666440993934);
        for (String id : List.of("G.M.0.25", "G.M.all"))
            check(rows.get(id), "ADD", 8, 6/16.0, -.27223399728338693, 2.371333220496967);
    }

    @Test void minimumMacAppliesToCollapsedMask() throws IOException {
        // None of the three sites has MAC 5, but the max mask has MAC 6.
        Path out = run(0, "mac", "max", "0.25", 5);
        assertEquals(Set.of("G.M.0.25"), results(out).keySet());
        assertTrue(Files.readString(out.resolve("excluded.tsv")).contains("G.M.singleton"));
        run(2, "no-tests", "max", "0.25", 7);
    }

    @Test void sumAndComphetDistinguishOverlappingCarriers() throws IOException {
        // Summation yields 42010011. The unphased comphet rule caps it at 22010011.
        var sum = results(run(0, "sum", "sum", "0.25", 1));
        var capped = results(run(0, "capped", "comphet", "0.25", 1));
        check(sum.get("G.M.0.25"), "ADD", 8, 9/48.0, -1.2875975914945128, 1.2363828969619812);
        check(capped.get("G.M.0.25"), "ADD", 8, 7/16.0, -.8129295693989245, 2.009274615847722);
    }

    @Test void dominanceAndRecessivityRecodeAfterCollapsing() throws IOException {
        var dom = results(run(0, "dom", "max", "0.25", 1, "--test", "dominant"));
        var rec = results(run(0, "rec", "max", "0.25", 1, "--test", "recessive"));
        check(dom.get("G.M.0.25"), "DOM", 8, 6/16.0, 2.8557731623169036, 3.2398579680155777);
        check(rec.get("G.M.0.25"), "REC", 8, 6/16.0, -7.208449908384055, 4.742666440993934);
        assertFalse(rec.containsKey("G.M.singleton"));
    }

    @Test void imputesOnlyIfEveryContributingSiteIsMissing() throws IOException {
        Path bed = Path.of(prefix + ".bed");
        byte[] calls = Files.readAllBytes(bed);
        calls[3 + 2] = (byte) 0xf4; // b missing for s1, c still has one copy
        calls[3 + 3] = (byte) 0xbd; // b and c missing for s4
        calls[3 + 5] = (byte) 0xed;
        Files.write(bed, calls);
        Files.writeString(masks, "M mis\n");
        var rows = results(run(0, "imputed", "max", "0.5", 1));
        check(rows.get("G.M.0.5"), "ADD", 7, 6/14.0, -.46626854572133464, 2.624584923797444);
    }

    @Test void oneVariantCanHaveDistinctAnnotationsInDifferentSets() throws IOException {
        Files.writeString(sets, Files.readString(sets) + "J 1 77 b\n");
        Files.writeString(annotations, Files.readString(annotations) + "b J high\n");
        var rows = results(run(0, "shared", "max", "0.25", 1));
        assertEquals(Set.of("G.M.singleton", "G.M.0.25", "J.H.0.25"), rows.keySet());
        assertEquals(.25, Double.parseDouble(rows.get("J.H.0.25").get("A1FREQ")), 1e-12);
    }

    @Test void duplicateAndUnresolvedMembersFailWithoutPublishing() throws IOException {
        Files.writeString(sets, "G 1 77 a,b,c,d,a\n");
        run(2, "duplicate", "max", "0.25", 1);
        Files.writeString(sets, "G 1 77 a,b,c,d\nJ 1 92 absent\n");
        Files.writeString(annotations, Files.readString(annotations) + "absent J mis\n");
        run(2, "unresolved", "max", "0.25", 1);
        Files.writeString(sets, "G 2 77 a,b,c,d\n");
        run(2, "mismatch", "max", "0.25", 1);
    }

    @Test void missingOrAmbiguousAnnotationsFailWithoutPublishing() throws IOException {
        String original = Files.readString(annotations);
        Files.writeString(annotations, original + "b G lof\n");
        run(2, "conflict", "max", "0.25", 1);
        Files.writeString(annotations, original.replace("b G mis\n", ""));
        run(2, "incomplete", "max", "0.25", 1);
        annotations = dir.resolve("unavailable");
        run(3, "missing", "max", "0.25", 1);
    }

    @Test void rejectsUnsupportedTestsAndInvalidCutoffs() throws IOException {
        run(2, "invalid", "sum", "0.25", 1, "--test", "recessive");
        run(2, "nonfinite", "max", "NaN", 1);
        run(2, "range", "max", "1.1", 1);
        run(2, "option", "max", "0.25", 1, "--trait", "binary");
    }
}
