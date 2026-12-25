/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FusionColocTest {
    @TempDir Path dir;
    private static final String MODELS = "PANEL\tID\tMODEL\tN\tvariants\tld\n";
    private static final String VAR = "SNP\tBP\tZ\tWEIGHT\ttop1\n";
    private static final String BASE = "liver\tG1\tblup\t300\tv.tsv\tld.tsv\n";
    private static final String LD = "SNP\ta\tb\na\t1\t.4\nb\t.4\t1\n";
    private static final String GWAS_N = "15000";

    private Path file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text);
    }

    @BeforeEach void inputs() throws IOException {
        file("ld.tsv", LD);
        file("v.tsv", VAR + "a\t100\t4\t.12\t.21\nb\t200\t1\t.06\t-.12\n");
    }

    private void invoke(int code, String name, String models, String cutoff, String... options) throws IOException {
        var args = new ArrayList<>(List.of("--models", file("models.tsv", models).toString(),
                "--coloc-p", cutoff, "--out", dir.resolve(name).toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int actual = FusionColoc.run(args.toArray(String[]::new), stream, stream);
            assertEquals(code, actual, () -> log.toString(StandardCharsets.UTF_8));
        }
        if (code != 0) {
            assertFalse(Files.exists(dir.resolve(name + "/results.tsv")));
            assertFalse(Files.readString(dir.resolve(name + "/WARNINGS.md")).isBlank());
        }
    }

    private List<Map<String,String>> fit(String name, String models, String cutoff, String... options) throws IOException {
        invoke(0, name, models, cutoff, options);
        var lines = Files.readAllLines(dir.resolve(name + "/results.tsv"));
        String[] header = lines.get(0).split("\t", -1);
        assertEquals(models.lines().count(), lines.size());
        var rows = new ArrayList<Map<String,String>>();
        for (int i = 1; i < lines.size(); i++) {
            String[] cells = lines.get(i).split("\t", -1);
            assertEquals(header.length, cells.length);
            var row = new LinkedHashMap<String,String>();
            for (int j = 0; j < cells.length; j++) assertNull(row.put(header[j], cells[j]));
            rows.add(row);
        }
        return rows;
    }

    private static void checkStatus(Map<String,String> row, String status) {
        assertEquals(status, row.get("STATUS"));
        double sum = 0;
        for (int i = 0; i < 5; i++) {
            String raw = row.get("RAW.PP" + i), printed = row.get("PP" + i);
            if ("OK".equals(status)) {
                double p = Double.parseDouble(raw);
                assertTrue(p >= 0 && p <= 1);
                sum += p;
                assertEquals(Math.rint(1000 * p) / 1000, Double.parseDouble(printed), 1e-14);
            } else {
                assertEquals("NA", raw);
                assertEquals("NA", printed);
            }
        }
        if ("OK".equals(status)) assertEquals(1, sum, 1e-12);
    }

    private static void samePosteriors(Map<String,String> a, Map<String,String> b) {
        checkStatus(a, "OK");
        checkStatus(b, "OK");
        for (int i = 0; i < 5; i++) assertEquals(a.get("RAW.PP" + i), b.get("RAW.PP" + i));
    }

    @Test void strictThresholdUsesFullPrecisionTwasP() throws IOException {
        file("strong.tsv", VAR + "a\t100\t6\t.12\t.21\nb\t200\t1\t.06\t-.12\n");
        String models = MODELS + BASE + "liver\tG2\tblup\t300\tstrong.tsv\tld.tsv\n";
        var first = fit("first", models, "0.05", "--gwas-n", GWAS_N);
        checkStatus(first.get(0), "OK");
        double z = (.12 * 4 + .06) / Math.sqrt(.12 * .12 + .06 * .06 + 2 * .4 * .12 * .06);
        assertEquals(z, Double.parseDouble(first.get(0).get("TWAS.Z")), 1e-12);
        String p = first.get(0).get("TWAS.P");
        assertEquals(2 * jdistlib.Normal.cumulative(-z, 0, 1, true, false), Double.parseDouble(p), 1e-14);
        var rerun = fit("equal", models, p, "--gwas-n", GWAS_N);
        checkStatus(rerun.get(0), "ABOVE_THRESHOLD");
        samePosteriors(first.get(1), rerun.get(1));
    }

    @Test void firstAbsoluteTop1TieDeterminesBothTwasAndColoc() throws IOException {
        file("tie.tsv", VAR + "a\t100\t4\t-.18\t-.18\nb\t200\t1\t.18\t.18\n");
        file("sparse.tsv", VAR + "a\t100\t4\t-.18\t-.18\nb\t200\t1\t0\t0\n");
        var rows = fit("ties", MODELS + "liver\tG1\ttop1\t300\ttie.tsv\tld.tsv\n"
                + "liver\tG2\ttop1\t300\tsparse.tsv\tld.tsv\n", "0.05", "--gwas-n", GWAS_N);
        assertEquals("top1", rows.get(0).get("MODEL"));
        assertEquals(-4, Double.parseDouble(rows.get(0).get("TWAS.Z")), 1e-12);
        samePosteriors(rows.get(0), rows.get(1));
    }

    @Test void panelSizesJoinByNameEvenForRepeatedGeneIds() throws IOException {
        Path sizes = file("sizes.tsv", "PANEL\tN\nbrain\t900\nliver\t300\n");
        String models = MODELS + BASE + "brain\tG1\tblup\t900\tv.tsv\tld.tsv\n";
        var direct = fit("direct", models, "0.05", "--gwas-n", GWAS_N);
        var byPanel = fit("panels", "PANEL\tID\tMODEL\tvariants\tld\n"
                + "liver\tG1\tblup\tv.tsv\tld.tsv\nbrain\tG1\tblup\tv.tsv\tld.tsv\n",
                "0.05", "--gwas-n", GWAS_N, "--panel-n", sizes.toString());
        assertEquals(List.of("liver", "brain"), byPanel.stream().map(r -> r.get("PANEL")).toList());
        assertEquals(List.of("G1", "G1"), byPanel.stream().map(r -> r.get("ID")).toList());
        assertNotEquals(direct.get(0).get("RAW.PP4"), direct.get(1).get("RAW.PP4"));
        for (int i = 0; i < 2; i++) samePosteriors(direct.get(i), byPanel.get(i));
    }

    @Test void nTotFillsAbsentModelSizeButUnresolvedRowsHaveNoPosterior() throws IOException {
        String models = MODELS.replace("N\t", "N\tN.tot\t")
                + "liver\tG1\tblup\t300\t300\tv.tsv\tld.tsv\n"
                + "liver\tG2\tblup\tNA\t300\tv.tsv\tld.tsv\n"
                + "liver\tG3\tblup\tNA\tNA\tv.tsv\tld.tsv\n";
        var rows = fit("fallback", models, "0.05", "--gwas-n", GWAS_N);
        samePosteriors(rows.get(0), rows.get(1));
        checkStatus(rows.get(2), "MISSING_EQTL_N");
    }

    @Test void missingEffectValuesDoNotSwitchToZAndGwasSize() throws IOException {
        String header = "SNP\tBP\tZ\tWEIGHT\ttop1\tBETA\tSE\n";
        String complete = header + "a\t100\t4\t.12\t.21\t.08\t.02\nb\t200\t1\t.06\t-.12\t.01\t.01\n";
        file("effects.tsv", complete);
        file("noBeta.tsv", complete.replace("\t.08\t", "\tNA\t"));
        file("noSe.tsv", complete.replace("\t.02\n", "\tNA\n"));
        String first = MODELS + BASE.replace("v.tsv", "effects.tsv");
        var direct = fit("effects", first, "0.05");
        var mixed = fit("mixed", first + "liver\tG2\tblup\t300\tnoBeta.tsv\tld.tsv\n"
                + "liver\tG3\tblup\t300\tnoSe.tsv\tld.tsv\n", "0.05", "--gwas-n", GWAS_N);
        samePosteriors(direct.get(0), mixed.get(0));
        checkStatus(mixed.get(1), "MISSING_GWAS_EFFECT");
        checkStatus(mixed.get(2), "MISSING_GWAS_EFFECT");
    }

    @Test void missingZIsImputedBeforeAssociationAndQualityFiltersArePreserved() throws IOException {
        file("missing.tsv", VAR + "a\t100\t4\t0\t.21\nb\t200\tNA\t.1\t-.12\n");
        file("complete.tsv", VAR + "a\t100\t4\t0\t.21\nb\t200\t4\t.1\t-.12\n");
        file("zero.tsv", VAR + "a\t100\t4\t0\t.21\nb\t200\t1\t0\t-.12\n");
        String models = MODELS + "liver\tG1\tblup\t300\tmissing.tsv\tld.tsv\n"
                + "liver\tG2\tblup\t300\tcomplete.tsv\tld.tsv\n"
                + "liver\tG3\tblup\t300\tzero.tsv\tld.tsv\n";
        var rows = fit("impute", models, "0.05", "--gwas-n", GWAS_N, "--max-impute", "0.5", "--min-r2pred", "0");
        // With one positively correlated predictor, dividing by the prediction SD recovers its Z.
        assertEquals(4, Double.parseDouble(rows.get(0).get("TWAS.Z")), 1e-12);
        checkStatus(rows.get(0), "OK");
        checkStatus(rows.get(1), "OK");
        for (int i = 0; i < 5; i++) {
            String key = "RAW.PP" + i;
            assertEquals(Double.parseDouble(rows.get(1).get(key)), Double.parseDouble(rows.get(0).get(key)), 1e-12);
        }
        checkStatus(rows.get(2), "ZERO_SELECTED_WEIGHTS");
        var low = fit("low", models, "0.05", "--gwas-n", GWAS_N, "--max-impute", "0.5", "--min-r2pred", "0.7");
        checkStatus(low.get(0), "LOW_IMPUTATION_QUALITY");
        var excess = fit("excess", models, "0.05", "--gwas-n", GWAS_N, "--max-impute", "0.49");
        checkStatus(excess.get(0), "TOO_MANY_MISSING_Z");
    }

    @Test void rejectsMisorderedLdAndConflictingTop1Weights() throws IOException {
        file("ld.tsv", "SNP\tb\ta\nb\t1\t.4\na\t.4\t1\n");
        invoke(2, "permuted", MODELS + BASE, "0.05", "--gwas-n", GWAS_N);
        file("ld.tsv", "SNP\ta\tb\nb\t1\t.4\na\t.4\t1\n");
        invoke(2, "rowids", MODELS + BASE, "0.05", "--gwas-n", GWAS_N);
        file("ld.tsv", LD);
        invoke(2, "conflict", MODELS + BASE.replace("blup", "top1"), "0.05", "--gwas-n", GWAS_N);
    }

    @Test void unavailableFilesSkipTheBatchWithoutPartialResults() throws IOException {
        invoke(3, "novariants", MODELS + BASE + "brain\tG2\tblup\t600\tabsent.tsv\tld.tsv\n",
                "0.05", "--gwas-n", GWAS_N);
        invoke(3, "nold", MODELS + BASE.replace("ld.tsv", "absent.tsv"), "0.05", "--gwas-n", GWAS_N);
    }
}
