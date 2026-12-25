/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** End-to-end native hard-call QC at, above and below a declared threshold. */
class PlinkQcBoundaryTest {
    @TempDir Path root;
    private int runNumber;

    // A1 dosage. The roster defines the first four people as controls. All eight are founders.
    private void panel(String... rows) throws Exception {
        var fam = new StringBuilder();
        var roster = new StringBuilder("fid\tiid\tinclude\tgroup\n");
        for (int i = 0; i < 8; i++) {
            fam.append("F S").append(i).append(" 0 0 1 -9\n");
            roster.append("F\tS").append(i).append("\tyes\t").append(i < 4 ? "control\n" : "case\n");
        }
        var bim = new StringBuilder();
        byte[] bed = new byte[3 + 2 * rows.length];
        bed[0] = 0x6c;
        bed[1] = 0x1b;
        bed[2] = 1;
        for (int v = 0; v < rows.length; v++) {
            bim.append("1 v").append(v).append(" 0 ").append(v + 1).append(" A G\n");
            assertEquals(8, rows[v].length());
            for (int i = 0; i < 8; i++) {
                int code = "2.10".indexOf(rows[v].charAt(i));
                assertTrue(code >= 0);
                bed[3 + 2*v + i/4] |= (byte)(code << (2*(i%4)));
            }
        }
        Files.write(root.resolve("in.bed"), bed);
        Files.writeString(root.resolve("in.bim"), bim);
        Files.writeString(root.resolve("in.fam"), fam);
        Files.writeString(root.resolve("samples.tsv"), roster);
    }

    private Path run(int expected, String... settings) throws Exception {
        Path out = root.resolve("run-" + ++runNumber);
        var options = new LinkedHashMap<String,String>();
        options.put("task", "qc");
        options.put("engine", "native");
        options.put("bfile", root.resolve("in").toString());
        options.put("samples", root.resolve("samples.tsv").toString());
        options.put("out", out.toString());
        options.put("genome-build", "GRCh38");
        options.put("chromosome-scope", "autosomes");
        options.put("qc-order", "samples-then-variants");
        options.put("unresolved-alleles", "exclude");
        options.put("maximum-sample-missing", "1");
        options.put("maximum-variant-missing", "1");
        options.put("minimum-maf", "0");
        options.put("minimum-mac", "0");
        options.put("frequency-population", "all");
        options.put("hwe-mode", "off");
        options.put("final-check", "fail");
        for (int i = 0; i < settings.length; i += 2) options.put(settings[i], settings[i+1]);
        if (!"off".equals(options.get("hwe-mode"))) {
            options.putIfAbsent("hwe-population", "controls");
            options.putIfAbsent("hwe-founders", "all");
            options.putIfAbsent("hwe-unreportable", "exclude");
        }
        var args = new ArrayList<>(List.of("plink-tools"));
        options.forEach((key,value) -> { args.add("--" + key); args.add(value); });
        var bytes = new ByteArrayOutputStream();
        int code;
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            code = JLinAlgCli.run(args.toArray(String[]::new), log, log);
        }
        String message = bytes.toString(StandardCharsets.UTF_8);
        if (Files.exists(out.resolve("WARNINGS.md"))) message += Files.readString(out.resolve("WARNINGS.md"));
        assertEquals(expected, code, message);
        for (String ext : List.of("bed","bim","fam"))
            assertEquals(code == 0, Files.isRegularFile(out.resolve("genotypes." + ext)), message);
        return out;
    }

    private String variant(Path out, int index, String column) throws Exception {
        var lines = Files.readAllLines(out.resolve("variant-decisions.tsv"));
        var fields = Arrays.asList(lines.get(0).split("\t", -1));
        String[] row = lines.get(index+1).split("\t", -1);
        assertEquals(fields.size(), row.length);
        assertEquals("v" + index, row[fields.indexOf("variant")]);
        return row[fields.indexOf(column)];
    }

    @Test void strictMafComparesIntegerCopiesToExactDecimalAndMacRemainsInclusive() throws Exception {
        // Two copies out of ten called alleles. All three decimal cutoffs round to the same double.
        panel("11000...", "01120112");
        String below = "0.19999999999999999999";
        String above = "0.20000000000000000001";
        assertEquals(.2, Double.parseDouble(below));
        assertEquals(.2, Double.parseDouble(above));
        Path defaults = run(0, "minimum-maf","0.2", "minimum-mac","2");
        assertEquals("true", variant(defaults, 0, "retained"));
        assertTrue(Files.readString(defaults.resolve("session.yaml")).contains("maf_comparison: ge"));
        for (String cutoff : List.of(below, "2e-1", above)) {
            Path out = run(0, "minimum-maf",cutoff, "minimum-mac","2", "maf-comparison","gt");
            assertEquals(cutoff.equals(below) ? "RETAINED" : "MAF_OR_MAC", variant(out, 0, "decision"), cutoff);
            assertEquals("10", variant(out, 0, "frequency_ref_allele_observations"));
            assertEquals("true", variant(out, 1, "retained"));
        }
    }

    @Test void strictZeroRequiresAnObservedMinorAllele() throws Exception {
        panel("00000000", "........", "01120112");
        Path inclusive = run(0, "maf-comparison","ge");
        Path strict = run(0, "maf-comparison","gt");
        for (int i = 0; i < 2; i++) {
            assertEquals("true", variant(inclusive, i, "retained"));
            assertEquals("MAF_OR_MAC", variant(strict, i, "decision"));
        }
        assertEquals("true", variant(strict, 2, "retained"));
    }

    @Test void noSurvivingVariantsStillRecordsEveryRejection() throws Exception {
        panel("01120112", "11111111");
        Path out = run(2, "minimum-maf",".5", "maf-comparison","gt");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("MAF_OR_MAC"));
        for (int i = 0; i < 2; i++) {
            assertEquals("false", variant(out, i, "retained"));
            assertEquals("MAF_OR_MAC", variant(out, i, "decision"));
        }
    }

    private void checkHweBoundary(String mode, double probability) throws Exception {
        for (String comparison : List.of("ge","gt")) {
            for (double p : new double[]{Math.nextDown(probability), probability, Math.nextUp(probability)}) {
                Path out = run(0, "hwe-mode",mode, "hwe-p",Double.toString(p), "hwe-comparison",comparison);
                boolean pass = comparison.equals("ge") ? probability >= p : probability > p;
                assertEquals(Boolean.toString(pass), variant(out, 0, "retained"), mode + " " + comparison + " " + p);
                assertEquals("true", variant(out, 1, "retained"));
            }
        }
    }

    @Test void hweComparesConditionalMassAtAdjacentThresholds() throws Exception {
        // Among three called controls the weights at 0 and 2 heterozygotes are 3 and 12.
        panel("200.0112", "01120112");
        checkHweBoundary("exact", .2);
        checkHweBoundary("midp", .1);
        Path kept = run(0, "hwe-mode","exact", "hwe-p",".2", "hwe-comparison","gt", "hwe-keep-fewhet","yes");
        assertEquals("true", variant(kept, 0, "retained"));
        Path scaled = run(0, "hwe-mode","midp", "hwe-p",".1", "hwe-comparison","gt", "hwe-k",".01");
        assertEquals("true", variant(scaled, 0, "retained"));
    }

    @Test void midpSingletonAndZeroCallPolicyAreDistinct() throws Exception {
        panel("00010112", "01120112", "....0112");
        checkHweBoundary("midp", .5);
        Path defaults = run(0, "hwe-mode","midp", "hwe-p",".5");
        assertTrue(Files.readString(defaults.resolve("session.yaml")).contains("hwe_comparison: ge"));
        assertEquals("true", variant(defaults, 0, "retained"));
        assertEquals("false", variant(defaults, 2, "retained"));
        Path strict = run(0, "hwe-mode","midp", "hwe-p",".5", "hwe-comparison","gt",
                "hwe-unreportable","retain-with-warning");
        assertEquals("false", variant(strict, 0, "retained"));
        assertEquals("true", variant(strict, 2, "retained"));
        assertEquals("NO_CALLS", variant(strict, 2, "hwe_reportability"));
        assertTrue(Files.readString(strict.resolve("WARNINGS.md")).contains("unreportable"));
    }

    @Test void finalRecheckUsesBothStrictPoliciesAfterSampleRemoval() throws Exception {
        // Removing S0 and S1 takes v0 from 5/16 to 3/12 and leaves a control singleton.
        panel("11101010", ".0110112", "0.110112");
        for (String policy : List.of("warn","fail")) {
            Path out = run(policy.equals("warn") ? 0 : 2, "qc-order","variants-then-samples",
                    "maximum-sample-missing","0", "minimum-maf",".25", "maf-comparison","gt",
                    "hwe-mode","midp", "hwe-p",".5", "hwe-comparison","gt", "final-check",policy);
            String session = Files.readString(out.resolve("session.yaml"));
            assertTrue(session.contains("maf_comparison: gt"));
            assertTrue(session.contains("hwe_comparison: gt"));
            assertEquals("RETAINED", variant(out, 0, "decision"));
            assertEquals("12", variant(out, 0, "frequency_ref_allele_observations"));
            assertEquals("2", variant(out, 0, "hwe_ref_called"));
            var violations = Files.readAllLines(out.resolve("final-threshold-violations.tsv"));
            assertEquals(2, violations.size());
            assertEquals("variant\tv0\t\tMAF_OR_MAC;HWE_OR_EXPLICIT_UNREPORTABLE_POLICY", violations.get(1));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("final-threshold-violations.tsv"));
        }
    }

    @Test void upperMafCutoffIsIndependentOfTheLowerBound() throws Exception {
        // Frequencies are 1/16, 2/16, 3/16, 4/16 and 8/16, respectively.
        panel("10000000", "11000000", "11100000", "11110000", "01120112");
        Path defaults = run(0, "minimum-maf",".125", "maximum-maf",".25");
        Path upper = run(0, "minimum-maf",".125", "maximum-maf",".25", "maximum-maf-comparison","lt");
        Path lower = run(0, "minimum-maf",".125", "maximum-maf",".25",
                "maximum-maf-comparison","le", "maf-comparison","gt");
        for (int i = 0; i < 5; i++) {
            assertEquals(Boolean.toString(i >= 1 && i <= 3), variant(defaults, i, "retained"));
            assertEquals(Boolean.toString(i >= 1 && i < 3), variant(upper, i, "retained"));
            assertEquals(Boolean.toString(i > 1 && i <= 3), variant(lower, i, "retained"));
        }
    }

    @Test void strictMissingnessAtBothLimitsRespectsTheRequestedOrder() throws Exception {
        // The only missing cell is exactly 1/4 of S0's markers and 1/8 of v0's samples.
        panel(".1120112", "01120112", "01120112", "01120112");
        Path defaults = run(0, "maximum-sample-missing",".25", "maximum-variant-missing",".125",
                "maximum-chromosome-sample-missing",".25");
        assertEquals(8, Files.readAllLines(defaults.resolve("genotypes.fam")).size());
        assertEquals("true", variant(defaults, 0, "retained"));
        for (String order : List.of("samples-then-variants", "variants-then-samples")) {
            boolean peopleFirst = order.equals("samples-then-variants");
            Path out = run(0, "qc-order",order, "maximum-sample-missing",".25", "maximum-variant-missing",".125",
                    "sample-missing-comparison","lt", "variant-missing-comparison","lt");
            var fam = Files.readAllLines(out.resolve("genotypes.fam"));
            assertEquals(peopleFirst ? 7 : 8, fam.size());
            assertEquals(!peopleFirst, fam.stream().anyMatch(line -> line.split("\\s+")[1].equals("S0")));
            assertEquals(peopleFirst ? "RETAINED" : "VARIANT_MISSINGNESS", variant(out, 0, "decision"));
        }
        Path inclusive = run(0, "maximum-sample-missing",".25", "maximum-variant-missing",".125",
                "sample-missing-comparison","le", "variant-missing-comparison","le");
        assertEquals(8, Files.readAllLines(inclusive.resolve("genotypes.fam")).size());
        assertEquals("true", variant(inclusive, 0, "retained"));
    }

    @Test void rejectsInvalidUnusedOrOriginalEngineFlagsBeforeCreatingOutput() throws Exception {
        panel("01120112");
        assertFalse(Files.exists(run(2, "hwe-comparison","ge")));
        assertFalse(Files.exists(run(2, "maf-comparison","gte")));
        assertFalse(Files.exists(run(2, "maximum-maf-comparison","lt")));
        assertFalse(Files.exists(run(2, "maximum-maf",".25", "maximum-maf-comparison","gt")));
        assertFalse(Files.exists(run(2, "variant-missing-comparison","gt")));
        assertFalse(Files.exists(run(2, "sample-missing-comparison","gt")));
        assertFalse(Files.exists(run(2, "hwe-mode","exact", "hwe-p",".1", "hwe-comparison","invalid")));
        for (String engine : List.of("plink1","plink2")) {
            assertFalse(Files.exists(run(2, "engine",engine, "maximum-maf",".25")));
            assertFalse(Files.exists(run(2, "engine",engine, "variant-missing-comparison","lt")));
            assertFalse(Files.exists(run(2, "engine",engine, "sample-missing-comparison","lt")));
            for (String comparison : List.of("ge","gt")) {
                assertFalse(Files.exists(run(2, "engine",engine, "maf-comparison",comparison)));
                var hwe = new ArrayList<>(List.of("engine",engine, "hwe-mode","exact",
                        "hwe-p",".1", "hwe-comparison",comparison));
                if (engine.equals("plink2")) hwe.addAll(List.of("hwe-k","0", "hwe-keep-fewhet","no"));
                assertFalse(Files.exists(run(2, hwe.toArray(String[]::new))));
            }
        }
    }

    @Test void largeAmbiguousTableFailsClosedButClearTailsRemainUsable() throws Exception {
        var p = PlinkQcHwe.test(2500, 5000, 2500, true);
        var settings = new PlinkQcPipeline.Settings("native", "samples-then-variants", 1, 1, 0, 0,
                "all", "midp", p.p(), 0, false, "all", "all", "exclude", "fail", 1, 640, 60, 1024);
        var bounds = new PlinkQcThresholds(settings, java.util.Map.of(
                "hwe-p", Double.toString(p.p()), "hwe-comparison", "gt"));
        var failure = assertThrows(java.io.IOException.class, () ->
                bounds.passHwe("v4", 2500, 5000, 2500, p, Math.log(p.p())));
        assertTrue(failure.getMessage().contains("v4"));
        assertFalse(bounds.passHwe("v5", 5000, 0, 5000, PlinkQcHwe.test(5000, 0, 5000, true), Math.log(p.p())));
    }
}
