/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieDosageTest {
    @TempDir Path dir;
    private Path bgen, sample, traits, loco;
    private List<String> ids;
    private int serial;

    @BeforeEach void setup() throws Exception {
        sample = dir.resolve("cohort A.sample");
        traits = dir.resolve("traits.txt");
        loco = dir.resolve("predictions.txt");
        ids = new ArrayList<>();
        StringBuilder ox = new StringBuilder("ID_1 ID_2 missing sex\n0 0 0 D\n");
        StringBuilder y = new StringBuilder("FID IID Q B\n");
        for (int i = 0; i < 16; i++) {
            ids.add("F_i" + i);
            ox.append("F i").append(i).append(" 0 ").append(1 + i % 2).append('\n');
            int k = 15 - i;
            y.append("F i").append(k).append(' ').append(k).append(' ').append(k % 4 < 2 ? 0 : 1).append('\n');
        }
        Files.writeString(sample, ox);
        Files.writeString(traits, y);
        var perm = new ArrayList<>(ids);
        Collections.reverse(perm);
        StringBuilder pred = new StringBuilder("FID_IID " + String.join(" ", perm) + "\n");
        for (int chr = 1; chr <= 23; chr++) pred.append(chr).append(" 0".repeat(16)).append('\n');
        Files.writeString(loco, pred);
        write("01");
    }

    private void write(String chromosome) throws Exception {
        bgen = dir.resolve("dosage" + (++serial) + ".bgen");
        var markers = new ArrayList<BgenLayout2.Variant>();
        for (String id : List.of("fraction", "uncertain", "empty", "fixed", "border", "certain"))
            markers.add(new BgenLayout2.Variant("variant", id, chromosome, 4000000 + markers.size(), "AT", "A"));
        BgenLayout2.write(bgen, ids, markers, "", 8, "zlib", false, (j, block) -> {
            for (int i = 0; i < 16; i++) {
                if (j == 2 || j == 0 && i == 15) block.add(Double.NaN, Double.NaN, Double.NaN);
                else if (j == 1) {
                    double a = i % 3 == 1 ? .4 : .6;
                    block.add(a, 0, 1 - a);
                } else if (j == 3) block.add(1, 0, 0);
                else if (j == 4 && i == 0) block.add(.2, .8, 0);
                else if (j == 4) block.add(1, 0, 0);
                else if (j == 0 && i % 2 == 0) block.add(.2, .4, .4);
                else if (i % 3 == 1) block.add(1, 0, 0);
                else if (i % 3 == 0) block.add(0, 0, 1);
                else block.add(0, 1, 0);
            }
        });
    }

    private Path run(int code, boolean oxford, boolean binary, String... flags) throws IOException {
        Path out = dir.resolve("run" + (++serial));
        var args = new ArrayList<>(List.of("--method", binary ? "bt-java" : "qt-java",
                "--genotypes", bgen.toString(), "--loco", loco.toString(), "--phenotypes", traits.toString(),
                "--phenotype-columns", binary ? "B" : "Q", "--out", out.toString()));
        if (oxford) args.addAll(List.of("--sample", sample.toString()));
        var extra = List.of(flags);
        if (!extra.contains("--format")) args.addAll(List.of("--format", "bgen"));
        if (!extra.contains("--min-mac")) args.addAll(List.of("--min-mac", "0.5"));
        if (!extra.contains("--allele-order")) args.addAll(List.of("--allele-order", "first"));
        args.addAll(extra);
        var bytes = new ByteArrayOutputStream();
        try (var print = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(code, RegenieToolsCli.run(args.toArray(String[]::new), print, print), bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        for (String table : List.of("results.tsv", "excluded.tsv", "dosages.tsv"))
            assertEquals(code == 0, Files.isRegularFile(out.resolve(table)));
        if (code != 0) assertTrue(bytes.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
        return out;
    }

    private static Map<String,String> record(Path out, String file, String id) throws IOException {
        try (var table = AnalysisFileSupport.open(out.resolve(file + ".tsv"), "ID")) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                if (id.equals(row.get("ID"))) return row.toMap();
            }
        }
        throw new AssertionError(file + " missing " + id);
    }

    @Test void unroundedDiploidCountsAndPosteriorVarianceBeforeImputation() throws Exception {
        Path out = run(0, false, false);
        var r = record(out, "dosages", "fraction");
        assertEquals("1", r.get("CHROM"));
        assertEquals("15", r.get("N_OBSERVED"));
        assertEquals("30", r.get("AN"));
        // Eight uncertain dosages with mean 1.2 and variance 0.56, seven hard calls.
        assertEquals(8 * .56, Double.parseDouble(r.get("POSTERIOR_VARIANCE_SUM")), 1e-13);
        double sum = 8 * 1.2 + 6;
        double f = sum / 30;
        assertEquals(sum, Double.parseDouble(r.get("AC")), 1e-13);
        assertEquals(f, Double.parseDouble(r.get("A1FREQ")), 1e-13);
        assertEquals(1 - 8 * .56 / (30 * f * (1 - f)), Double.parseDouble(r.get("INFO")), 1e-13);
        assertEquals("15", record(out, "results", "fraction").get("N"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Mean-imputed 1"));
        assertFalse(Files.exists(out.resolve("x-variants.tsv")));
    }

    @Test void signedInfoRetainedInAuditAndOptionalFilter() throws Exception {
        Path out = run(0, true, false);
        assertTrue(Double.parseDouble(record(out, "dosages", "uncertain").get("INFO")) < 0);
        assertEquals("NA", record(out, "results", "uncertain").get("INFO"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NEGATIVE INFO"));
        Path filtered = run(0, true, false, "--min-info", "0");
        var row = record(filtered, "excluded", "uncertain");
        assertEquals("LOW_INFO", row.get("REASON"));
        assertEquals(record(out, "dosages", "uncertain").get("INFO"), row.get("INFO"));
        assertEquals("1.0", record(run(0, true, false, "--min-info", "1"), "results", "certain").get("INFO"));
    }

    @Test void missingFixedAndFractionalMac() throws Exception {
        var out = run(0, true, false, "--min-mac", "0.81");
        assertEquals("NO_CALLS", record(out, "excluded", "empty").get("REASON"));
        assertEquals("NA", record(out, "excluded", "empty").get("INFO"));
        assertEquals("MONOMORPHIC", record(out, "excluded", "fixed").get("REASON"));
        assertEquals("LOW_MAC", record(out, "excluded", "border").get("REASON"));
        assertEquals(.8, Double.parseDouble(record(out, "dosages", "border").get("MAC")), 1e-15);
        assertEquals("ADD", record(run(0, true, false, "--min-mac", "0.8"), "results", "border").get("TEST"));
    }

    @Test void reversingReferenceReversesEffect() throws Exception {
        var forward = record(run(0, true, false), "results", "fraction");
        var other = record(run(0, true, false, "--allele-order", "last"), "results", "fraction");
        assertEquals("AT", forward.get("ALLELE0"));
        assertEquals("AT", other.get("ALLELE1"));
        assertEquals(-Double.parseDouble(forward.get("BETA")), Double.parseDouble(other.get("BETA")), 1e-11);
        assertEquals(Double.parseDouble(forward.get("INFO")), Double.parseDouble(other.get("INFO")), 1e-13);
    }

    @Test void binaryCaseFrequenciesIgnoreMissingGenotypes() throws Exception {
        var row = record(run(0, true, true), "dosages", "fraction");
        assertEquals("7", row.get("N_CASES"));
        assertEquals("8", row.get("N_CONTROLS"));
        assertEquals((4 * 1.2 + 3)/14, Double.parseDouble(row.get("A1FREQ_CASES")), 1e-13);
        assertEquals((4 * 1.2 + 3)/16, Double.parseDouble(row.get("A1FREQ_CONTROLS")), 1e-13);
    }

    @Test void xUncompensatedPreservesUncertaintyAndReportsNoHardCalls() throws Exception {
        write("X");
        var out = run(0, true, true, "--genome-build", "b38", "--skip-dosage-comp", "true");
        var row = record(out, "dosages", "fraction");
        assertEquals("22", row.get("AN"));
        assertEquals(4.8 + 6, Double.parseDouble(row.get("AC")), 1e-13);
        assertEquals(10.8/22, Double.parseDouble(row.get("A1FREQ")), 1e-13);
        assertEquals(10.8/15, Double.parseDouble(row.get("MEAN_DOSAGE")), 1e-13);
        assertEquals(5.4/10, Double.parseDouble(row.get("A1FREQ_CASES")), 1e-13);
        assertEquals(5.4/12, Double.parseDouble(row.get("A1FREQ_CONTROLS")), 1e-13);
        assertEquals("NA", record(out, "x-variants", "fraction").get("N_HET_MALE"));
        assertEquals(8 * .56, Double.parseDouble(row.get("POSTERIOR_VARIANCE_SUM")), 1e-13);
    }

    @Test void legacyBgenProfilePreservesActualSampleSexAndWarns() throws Exception {
        write("23");
        var out = run(0, true, false, "--genome-build", "b38", "--x-profile", "2.2.4", "--sex-specific", "male");
        assertEquals("8", record(out, "results", "certain").get("N"));
        assertEquals("8", record(out, "x-variants", "certain").get("AN"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Oxford header"));
    }

    @Test void noInferredSexForEmbeddedIds() throws Exception {
        run(2, false, false, "--sex-specific", "female");
        write("X");
        run(2, true, false);
        run(2, false, false, "--genome-build", "b38");
    }

    @Test void sampleMismatchAndCorruptLateBlockCannotPublishPartialResults() throws Exception {
        String original = Files.readString(sample);
        Files.writeString(sample, original.replace("F i15 ", "F other "));
        run(2, true, false);
        Files.writeString(sample, original);
        Files.write(bgen, Arrays.copyOf(Files.readAllBytes(bgen), (int)Files.size(bgen)-1));
        run(2, true, false);
    }

    @Test void missingInputSkipsButInvalidFiltersFail() throws Exception {
        for (String bound : List.of("-0.01", "1.1", "NaN", "Infinity"))
            run(2, true, false, "--min-info", bound);
        run(2, true, false, "--min-mac", "0.4");
        run(2, true, true, "--min-mac", "100");
        run(2, true, false, "--format", "bed");
        sample = dir.resolve("missing.sample");
        run(3, true, false);
        bgen = dir.resolve("missing.bgen");
        run(3, false, false);
    }
}
