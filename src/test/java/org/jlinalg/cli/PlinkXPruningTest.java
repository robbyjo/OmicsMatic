/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkXPruningTest {
    @TempDir Path root;

    private record Pair(String chromosome, String name, int bp) {}
    private static final Pair AUTO = new Pair("1", "auto", 100);
    private static final Pair PAR1 = new Pair("X", "left", 200000);
    private static final Pair X = new Pair("X", "mid", 10000000);
    private static final Pair PAR2 = new Pair("X", "right", 155000000);

    // Female and male founders deliberately share IIDs but have distinct FIDs.
    // The 8 extra samples include four unknown-sex founders and four female nonfounders.
    private void panel(boolean partial, Pair... pairs) throws IOException {
        var fam = new ArrayList<String>();
        for (int i = 0; i < 64; i++) fam.add("F I" + i + " 0 0 2 -9");
        for (int i = 0; i < 64; i++) fam.add("M I" + i + " 0 0 1 -9");
        for (int i = 0; i < 4; i++) fam.add("U U" + i + " 0 0 0 -9");
        for (int i = 0; i < 4; i++) fam.add("F child" + i + " 0 I" + i + " 2 -9");
        Files.write(root.resolve("panel.fam"), fam);
        var bim = new ArrayList<String>();
        try (var bed = Files.newOutputStream(root.resolve("panel.bed"))) {
            bed.write(new byte[]{0x6c, 0x1b, 1});
            for (Pair pair : pairs) {
                for (int j = 0; j < 2; j++) {
                    bim.add(pair.chromosome + " " + pair.name + j + " 0 " + (pair.bp + j) + " A G");
                    for (int base = 0; base < fam.size(); base += 4) {
                        int packed = 0;
                        for (int k = 0; k < 4; k++)
                            packed |= call(base + k, j, partial) << (2 * k);
                        bed.write(packed);
                    }
                }
            }
        }
        Files.write(root.resolve("panel.bim"), bim);
    }

    // BED codes 0 and 3 are opposite homozygotes, 2 heterozygous, 1 missing.
    // The second marker's 24 carriers are all in the first half of females
    // but the second half of males. Female r² is 3/5 and pooled r² is zero.
    private static int call(int sample, int marker, boolean partial) {
        if (sample >= 128) return 0;
        int i = sample % 64;
        if (marker == 0) return i < 32 ? 0 : 3;
        if (sample >= 64) return i >= 32 && i < 56 ? 0 : 3;
        if (partial && i % 32 >= 30) return 1;
        if (i < 24) return partial ? 2 : 0;
        return 3;
    }

    private Path run(int expected, String build, String... options) {
        var out = root.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--task", "prune", "--engine", "native", "--chromosome-scope", "r051",
                "--genome-build", build, "--bfile", root.resolve("panel").toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            for (String file : List.of("prune.in", "prune.out", "decisions.tsv"))
                assertFalse(Files.exists(out.resolve(file)), file);
        }
        return out;
    }

    private static Map<String,CSVRecord> decisions(Path out) throws IOException {
        var rows = new LinkedHashMap<String,CSVRecord>();
        try (var table = PhmTables.open(out.resolve("decisions.tsv"), "SNP", "region", "founders")) {
            for (var row : table) assertNull(rows.put(row.get("SNP"), row));
        }
        return rows;
    }

    private static void checkRegion(CSVRecord row, String region, int founders, int called) {
        assertEquals(region, row.get("region"));
        assertEquals(founders, Integer.parseInt(row.get("founders")));
        assertEquals(called, Integer.parseInt(row.get("called")));
    }

    @Test void regionsRestartWindowsAndNonParUsesOnlyFemaleFounders() throws IOException {
        panel(false, AUTO, PAR1, X, PAR2);
        Path out = run(0, "GRCh37");
        // Identical first markers must never compete across chromosome or PAR boundaries.
        assertEquals(List.of("auto0", "auto1", "left0", "left1", "mid0", "right0", "right1"),
                Files.readAllLines(out.resolve("prune.in")));
        assertEquals(List.of("mid1"), Files.readAllLines(out.resolve("prune.out")));
        var rows = decisions(out);
        assertEquals(8, rows.size());
        for (int j = 0; j < 2; j++) {
            checkRegion(rows.get("auto" + j), "AUTOSOME", 128, 128);
            checkRegion(rows.get("left" + j), "PAR1", 128, 128);
            checkRegion(rows.get("mid" + j), "X_NONPAR", 64, 64);
            checkRegion(rows.get("right" + j), "PAR2", 128, 128);
        }
        var drop = rows.get("mid1");
        assertEquals("DROP_LD", drop.get("decision"));
        assertEquals("mid0", drop.get("conflict_with"));
        assertEquals("64", drop.get("paired_calls"));
        assertEquals(.375, Double.parseDouble(drop.get("maf")), 1e-12);
        assertEquals(.6, Double.parseDouble(drop.get("r2")), 1e-12);
    }

    @Test void buildChangesTheFounderSetAndFitAtTheSameXPositions() throws IOException {
        // At 2.75 Mb these markers lie beyond PAR1 on GRCh37, inside PAR1 on GRCh38.
        panel(false, new Pair("X", "edge", 2750000));
        Path oldBuild = run(0, "GRCh37"), newBuild = run(0, "GRCh38");
        checkRegion(decisions(oldBuild).get("edge1"), "X_NONPAR", 64, 64);
        checkRegion(decisions(newBuild).get("edge1"), "PAR1", 128, 128);
        assertEquals(List.of("edge1"), Files.readAllLines(oldBuild.resolve("prune.out")));
        assertEquals(List.of("edge0", "edge1"), Files.readAllLines(newBuild.resolve("prune.in")));
    }

    @Test void femaleHeterozygotesAndPairwiseMissingCallsUseDifferentDenominators() throws IOException {
        panel(true, X);
        Path out = run(0, "GRCh37");
        var rows = decisions(out);
        checkRegion(rows.get("mid0"), "X_NONPAR", 64, 64);
        var drop = rows.get("mid1");
        checkRegion(drop, "X_NONPAR", 64, 60);
        // 24 heterozygotes among 60 observed females. Paired counts are 24/30 versus 0/30.
        assertEquals(.2, Double.parseDouble(drop.get("maf")), 1e-12);
        assertEquals("60", drop.get("paired_calls"));
        assertEquals(2.0 / 3, Double.parseDouble(drop.get("r2")), 1e-12);
        assertEquals(List.of("mid1"), Files.readAllLines(out.resolve("prune.out")));
    }

    @Test void keepUsesBothFamilyAndIndividualIdsAndExtractPreservesBimOrder() throws IOException {
        panel(false, AUTO, PAR1, X, PAR2);
        var selected = new ArrayList<String>();
        for (int i = 63; i >= 0; i--) {
            selected.add("M I" + i);
            if (i % 32 < 30) selected.add("F I" + i);
        }
        Path keep = Files.write(root.resolve("keep"), selected);
        Path extract = Files.write(root.resolve("extract"), List.of("mid1", "auto1", "mid0", "auto0"));
        Path out = run(0, "GRCh37", "--keep", keep.toString(), "--extract", extract.toString());
        assertEquals(List.of("auto0", "auto1", "mid0"), Files.readAllLines(out.resolve("prune.in")));
        assertEquals(List.of("mid1"), Files.readAllLines(out.resolve("prune.out")));
        var rows = decisions(out);
        assertEquals(List.of("auto0", "auto1", "mid0", "mid1"), List.copyOf(rows.keySet()));
        checkRegion(rows.get("auto1"), "AUTOSOME", 124, 124);
        checkRegion(rows.get("mid1"), "X_NONPAR", 60, 60);
        assertEquals(.4, Double.parseDouble(rows.get("mid1").get("maf")), 1e-12);
        assertEquals(2.0 / 3, Double.parseDouble(rows.get("mid1").get("r2")), 1e-12);
    }

    @Test void femaleMinimumOnlyAppliesWhenNonParIsSelected() throws IOException {
        panel(false, AUTO, PAR1, X);
        var selected = new ArrayList<String>();
        selected.add("F I0");
        for (int i = 0; i < 64; i++) selected.add("M I" + i);
        Path keep = Files.write(root.resolve("keep"), selected);
        run(2, "GRCh37", "--keep", keep.toString());
        Path extract = Files.write(root.resolve("extract"), List.of("left0", "left1", "auto0", "auto1"));
        Path out = run(0, "GRCh37", "--keep", keep.toString(), "--extract", extract.toString());
        checkRegion(decisions(out).get("left0"), "PAR1", 65, 65);
    }

    @Test void rejectsInvalidBuildAndSkipsMissingInputWithoutPartialLists() throws IOException {
        Path missing = run(3, "GRCh37");
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
        panel(false, AUTO, X);
        run(2, "GRCh36");
        run(3, "GRCh38", "--keep", root.resolve("absent.keep").toString());
    }
}
