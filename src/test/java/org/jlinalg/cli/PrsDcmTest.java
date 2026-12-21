/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PrsDcmTest {
    @TempDir Path dir;

    // Each ancestry has 96 controls, 96 cases (32 each positive, negative, uncertain)
    // and two unphenotyped participants. Draw scores and PCs independently of those labels.
    private static String input(String cohort, boolean constantPc, boolean controlsOnly) {
        var text = new StringBuilder("FID\tIID\tancestry\tsex\tage\toutcome\tcarrier");
        for (int j = 1; j <= 10; j++) text.append("\tPC").append(j);
        text.append(cohort.equals("aou") ? "\tPGS004946\tPGS004947\n" : "\tPGS004950\tPGS004951\n");
        var rng = new Random(20261221L);
        int id = 0;
        for (String ancestry : List.of("EUR", "AFR", "AMR", "OTHER")) {
            for (String sex : List.of("F", "M")) {
                for (int i = 0; i <= 96; i++) {
                    String outcome = i == 96 ? "NA" : controlsOnly || i < 48 ? "0" : "1";
                    String carrier = switch (i % 3) {
                        case 0 -> "0";
                        case 1 -> "1";
                        default -> "NA";
                    };
                    text.append("family\tperson").append(++id).append('\t').append(ancestry)
                            .append('\t').append(sex).append('\t').append(25 + rng.nextInt(56))
                            .append('\t').append(outcome).append('\t').append(carrier);
                    for (int j = 0; j < 10; j++)
                        text.append('\t').append(constantPc && j == 0 ? 1.0 : rng.nextGaussian());
                    text.append('\t').append(rng.nextGaussian()).append('\t').append(rng.nextGaussian()).append('\n');
                }
            }
        }
        return text.toString();
    }

    private Path run(int code, String data, String cohort, String sd, String... extra) throws Exception {
        Path folder = Files.createTempDirectory(dir, "dcm");
        Path file = folder.resolve("data.tsv"), out = folder.resolve("out");
        if (data != null) Files.writeString(file, data);
        var args = new ArrayList<>(List.of("dcm", "--input", file.toString(), "--cohort", cohort,
                "--standardize", sd, "--out", out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(code, PrsValidationCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        if (code != 0) {
            assertTrue(log.toString(UTF_8).contains(code == 2 ? "FAIL2" : "SKIP3"), log.toString(UTF_8));
            for (String name : List.of("associations.tsv", "discrimination.tsv", "carrier.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private static Map<String,List<Map<String,String>>> results(Path dir, int expected) throws Exception {
        var groups = new TreeMap<String,List<Map<String,String>>>();
        var models = new HashSet<String>();
        try (var t = PhmTables.open(dir.resolve("associations.tsv"), "model", "group", "n", "cases",
                "controls", "beta", "se", "p", "or", "low", "high")) {
            var rows = t.getRecords();
            assertEquals(expected, rows.size());
            for (var r : rows) {
                assertTrue(r.isConsistent());
                assertEquals(Integer.parseInt(r.get("n")), Integer.parseInt(r.get("cases"))
                        + Integer.parseInt(r.get("controls")));
                double odds = Double.parseDouble(r.get("or")), p = Double.parseDouble(r.get("p"));
                assertTrue(Double.isFinite(Double.parseDouble(r.get("beta"))));
                assertTrue(Double.parseDouble(r.get("se")) > 0);
                assertTrue(p >= 0 && p <= 1);
                assertTrue(0 < odds && Double.parseDouble(r.get("low")) < odds
                        && odds < Double.parseDouble(r.get("high")));
                models.add(r.get("model"));
                groups.computeIfAbsent(r.get("group"), k -> new ArrayList<>()).add(r.toMap());
            }
        }
        assertEquals(2, models.size());
        for (var pair : groups.values()) {
            assertEquals(2, pair.size());
            assertNotEquals(pair.get(0).get("model"), pair.get(1).get("model"));
        }
        try (var t = PhmTables.open(dir.resolve("discrimination.tsv"))) {
            assertFalse(t.getRecords().isEmpty());
        }
        return groups;
    }

    private static void counts(Map<String,List<Map<String,String>>> groups, String group, int cases, int controls) {
        assertTrue(groups.containsKey(group), group);
        for (var row : groups.get(group)) {
            assertEquals(cases, Integer.parseInt(row.get("cases")), group);
            assertEquals(controls, Integer.parseInt(row.get("controls")), group);
        }
    }

    @Test void allOfUsUsesBothScoresAndKeepsOtherAncestriesInPooledAnalysis() throws Exception {
        Path out = run(0, input("aou", false, false), "aou", "sample",
                "--tertiles", "pooled", "--carrier-adjustment", "covariates", "--tertile-score", "mtag");
        var groups = results(out, 8);
        counts(groups, "ALL", 384, 384);
        for (String label : List.of("EUR", "AFR", "AMR")) counts(groups, label, 96, 96);
        try (var t = PhmTables.open(out.resolve("carrier.tsv"))) {
            assertEquals(24, t.getRecords().size());
        }
    }

    @Test void withinGroupTertilesCanUseAnUnadjustedGwasScoreContrast() throws Exception {
        Path out = run(0, input("aou", false, false), "aou", "population",
                "--tertiles", "within", "--carrier-adjustment", "none", "--tertile-score", "gwas");
        try (var t = PhmTables.open(out.resolve("carrier.tsv"))) {
            assertEquals(24, t.getRecords().size());
        }
    }

    @Test void amsterdamCarrierSubgroupsKeepAllControlsAndOmitUncertainCases() throws Exception {
        Path out = run(0, input("aumc", false, false), "aumc", "population");
        var groups = results(out, 22);
        counts(groups, "ALL", 384, 384);
        counts(groups, "EUR", 96, 96);
        counts(groups, "NON_EUR", 288, 288);
        for (String label : List.of("POSITIVE", "NEGATIVE")) {
            counts(groups, label, 128, 384);
            counts(groups, "EUR_" + label, 32, 96);
        }
    }

    @Test void wrongTrainingSetInvalidCodesAndDuplicatePeopleFail() throws Exception {
        String data = input("aou", false, false);
        run(2, data, "aumc", "sample");
        run(2, data.replaceFirst("person2\\t", "person1\t"), "aou", "sample");
        run(2, data.replaceFirst("\\tEUR\\t", "\tunknown\t"), "aou", "sample");
        run(2, data.replaceFirst("\\t0\\t0\\t", "\t2\t0\t"), "aou", "sample");
        run(2, data.replaceFirst("\\t0\\t0\\t", "\t0\t2\t"), "aou", "sample");
        run(2, input("aou", true, false), "aou", "sample");
    }

    @Test void missingStudyOrNoCasesSkipsAnalysis() throws Exception {
        run(3, null, "aou", "sample");
        run(3, input("aou", false, true), "aou", "sample");
    }
}
