/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PlinkContrastsTest {
    @TempDir Path root;
    private Path prefix, cohort;
    private static final int N = 80;
    private static final String CONTRASTS = "before11,after10,before9";
    private static final String HEADER = "fid\tiid\tbefore11\tafter10\tbefore9\tAGE\tbmi";

    @BeforeEach void prepare() throws IOException {
        prefix = root.resolve("artificial family");
        cohort = root.resolve("cohort.tsv");
        var fam = new StringBuilder();
        for (int i = 0; i < N; i++) fam.append("F s").append(i).append(" 0 0 0 -9\n");
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(Path.of(prefix + ".bim"), "1 gapped 0 10 A G\n1 full 0 20 A C\n2 fixed 0 30 T G\n");
        var bytes = new ByteArrayOutputStream();
        bytes.writeBytes(new byte[]{108, 27, 1});
        var random = new Random(7923);
        for (int v = 0; v < 3; v++) {
            for (int start = 0; start < N; start += 4) {
                int packed = 0;
                for (int j = 0; j < 4; j++) {
                    int i = start + j;
                    int code = v == 2 ? 3 : switch (random.nextInt(3)) {
                        case 0 -> 0;
                        case 1 -> 2;
                        default -> 3;
                    };
                    if (v == 0 && (i == 3 || i == 35)) code = 1;
                    packed |= code << (2 * j);
                }
                bytes.write(packed);
            }
        }
        Files.write(Path.of(prefix + ".bed"), bytes.toByteArray());
        writeCohort(0, false);
    }

    private void writeCohort(int control, boolean gaps) throws IOException {
        String c = Integer.toString(control), y = Integer.toString(control + 1);
        var rows = new ArrayList<String>();
        rows.add(HEADER);
        // The first 32 are controls. The last four sit outside all comparisons.
        // Cases 32..47 are nested in 32..55. Cases 56..75 are independent of both.
        for (int i = N - 1; i >= 0; i--) {
            String early = i < 32 ? c : i < 56 ? y : ".";
            String late = i < 32 && i != 5 ? c : i >= 56 && i < 76 ? y : ".";
            String nested = i < 32 && i != 4 ? c : i >= 32 && i < 48 ? y : ".";
            String age = Integer.toString(20 + (i * 13) % 39 + i % 7);
            String bmi = Integer.toString(18 + (i * 7) % 17);
            if (gaps) {
                if (i == 0) early = "NA";
                if (i == 32) nested = "NA";
                if (i == 56) late = "NA";
                if (i == 1 || i == 33) age = "NA";
                if (i == 2 || i == 34) bmi = "NA";
            }
            rows.add(String.join("\t", "F", "s" + i, early, late, nested, age, bmi));
        }
        Files.write(cohort, rows);
    }

    private Path scan(int expected, String name, String contrasts, String model, String coding,
                      String missing, boolean quadratic, String... extra) throws IOException {
        Path out = root.resolve(name);
        var args = new ArrayList<>(List.of("--task", "glm", "--engine", "native",
                "--bfile", prefix.toString(), "--cohort", cohort.toString(), "--genome-build", "GRCh38",
                "--model", model, "--missing", missing, "--covariates", "AGE", "--out", out.toString()));
        if (contrasts != null) args.addAll(List.of("--contrasts", contrasts));
        if (coding != null) args.addAll(List.of("--binary-coding", coding));
        if (quadratic) args.addAll(List.of("--adjust-quadratic", "bmi"));
        args.addAll(List.of(extra));
        var data = new ByteArrayOutputStream();
        try (var log = new PrintStream(data)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), log, log), data::toString);
        }
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(data.toString().contains(code), data::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
            for (String entry : List.of("results.tsv", "issues.tsv", "panels.tsv", "membership.tsv", "overlap.tsv", "work"))
                assertFalse(Files.exists(out.resolve(entry)), entry);
        }
        return out;
    }

    private Path fit(int expected, String name) throws IOException {
        return scan(expected, name, CONTRASTS, "logistic", "0/1", "exclude", true);
    }

    @Test void overlapCountsSharedControlsAndNestedCasesBeforeGenotypeLoss() throws IOException {
        writeCohort(0, true);
        var out = fit(0, "run");
        var membership = Files.readAllLines(out.resolve("membership.tsv"));
        assertEquals("stratum\tpanel\toutside\tmissing\tcases\tcontrols", membership.get(0));
        assertEquals(7, membership.size());
        assertEquals(Set.of("before11\tbase\t24\t3\t23\t30", "before11\tquadratic\t24\t5\t22\t29",
                        "after10\tbase\t29\t2\t19\t30", "after10\tquadratic\t29\t3\t19\t29",
                        "before9\tbase\t33\t3\t14\t30", "before9\tquadratic\t33\t5\t13\t29"),
                new HashSet<>(membership.subList(1, membership.size())));
        var pairs = Files.readAllLines(out.resolve("overlap.tsv"));
        assertEquals("panel\tleft\tright\tshared_cases\tshared_controls", pairs.get(0));
        assertEquals(7, pairs.size());
        assertEquals(List.of("base\tbefore11\tafter10\t0\t29", "base\tbefore11\tbefore9\t14\t29",
                "base\tafter10\tbefore9\t0\t29"), pairs.stream().filter(s -> s.startsWith("base\t")).toList());
        assertEquals(List.of("quadratic\tbefore11\tafter10\t0\t28", "quadratic\tbefore11\tbefore9\t13\t28",
                "quadratic\tafter10\tbefore9\t0\t28"), pairs.stream().filter(s -> s.startsWith("quadratic\t")).toList());
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "stratum", "panel", "id", "n", "cases", "controls")) {
            var rows = table.getRecords();
            assertEquals(12, rows.size());
            var gapped = rows.stream().filter(r -> r.get("stratum").equals("before9")
                    && r.get("panel").equals("base") && r.get("id").equals("gapped")).findFirst().orElseThrow();
            assertEquals("42", gapped.get("n"));
            assertEquals("13", gapped.get("cases"));
            assertEquals("29", gapped.get("controls"));
        }
        assertEquals(7, Files.readAllLines(out.resolve("issues.tsv")).size());
    }

    private static List<String> rowsFor(Path out, String file, String group) throws IOException {
        return Files.readAllLines(out.resolve(file)).stream().filter(s -> s.startsWith(group + "\t"))
                .map(s -> s.substring(s.indexOf('\t') + 1)).toList();
    }

    @Test void estimatesAndWithheldTestsMatchThreeIndependentPhenotypes() throws IOException {
        writeCohort(0, true);
        var source = Files.readAllLines(cohort);
        var combined = fit(0, "joint");
        var names = CONTRASTS.split(",");
        for (int j = 0; j < names.length; j++) {
            var single = new ArrayList<String>();
            single.add("fid\tiid\tphenotype\tAGE\tbmi");
            for (String line : source.subList(1, source.size())) {
                String[] f = line.split("\t");
                String value = f[j+2].equals(".") ? "NA" : f[j+2];
                single.add(String.join("\t", f[0], f[1], value, f[5], f[6]));
            }
            Files.write(cohort, single);
            var individual = scan(0, names[j], null, "logistic", "0/1", "exclude", true);
            for (String file : List.of("results.tsv", "issues.tsv")) {
                var expected = rowsFor(individual, file, "all");
                assertFalse(expected.isEmpty());
                assertEquals(expected, rowsFor(combined, file, names[j]), names[j] + " " + file);
            }
        }
    }

    @Test void dotsAreOutsideEvenWithStrictMissingPolicyAndBothCodingsAgree() throws IOException {
        var a = scan(0, "zero", CONTRASTS, "firth-fallback", "0/1", "error", true);
        writeCohort(1, false);
        var b = scan(0, "one", CONTRASTS, "firth-fallback", "1/2", "error", true);
        for (String file : List.of("results.tsv", "issues.tsv", "membership.tsv", "overlap.tsv", "panels.tsv"))
            assertEquals(-1, Files.mismatch(a.resolve(file), b.resolve(file)), file);
        writeCohort(0, true);
        scan(2, "missing", CONTRASTS, "logistic", "0/1", "error", true);
    }

    @Test void twoComparisonsWithOnlyBasePanelHaveOneUnorderedPair() throws IOException {
        var rows = Files.readAllLines(cohort);
        rows.replaceAll(line -> {
            var f = line.split("\t");
            return String.join("\t", f[0], f[1], f[2], f[4], f[5]);
        });
        Files.write(cohort, rows);
        var out = scan(0, "pair", "before11,before9", "firth", "0/1", "error", false);
        assertEquals(List.of("panel\tleft\tright\tshared_cases\tshared_controls",
                "base\tbefore11\tbefore9\t16\t31"), Files.readAllLines(out.resolve("overlap.tsv")));
        assertEquals(3, Files.readAllLines(out.resolve("membership.tsv")).size());
    }

    @ParameterizedTest
    @ValueSource(strings = {"before11", "before11,before11,before9", "before11,BEFORE11,before9",
            "before11,age,before9", "before11,bMi,before9", "before11,bad-name,before9",
            "before11,,before9", "before11,after10,"})
    void rejectsInvalidNamesEvenWhenHeaderMatches(String names) throws IOException {
        var rows = Files.readAllLines(cohort);
        if (!names.contains(",")) {
            rows.replaceAll(line -> {
                var f = line.split("\t");
                return String.join("\t", f[0], f[1], f[2], f[5], f[6]);
            });
        }
        rows.set(0, "fid\tiid\t" + names.replace(',', '\t') + "\tAGE\tbmi");
        Files.write(cohort, rows);
        scan(2, "names", names, "logistic", "0/1", "exclude", true);
    }

    @Test void rejectsTooManyContrasts() throws IOException {
        String names = String.join(",", IntStream.range(0, 65).mapToObj(i -> "y" + i).toList());
        var rows = Files.readAllLines(cohort);
        rows.set(0, "fid\tiid\t" + names.replace(',', '\t') + "\tAGE\tbmi");
        for (int j = 1; j < rows.size(); j++) {
            var f = rows.get(j).split("\t");
            rows.set(j, f[0] + "\t" + f[1] + ("\t" + f[2]).repeat(65) + "\t" + f[5] + "\t" + f[6]);
        }
        Files.write(cohort, rows);
        scan(2, "limit", names, "logistic", "0/1", "exclude", true);
    }

    @Test void rejectsConflictingRolesEvenWhenCovariateIsMissing() throws IOException {
        var rows = Files.readAllLines(cohort);
        rows.set(N, "F\ts0\t0\t.\t1\tNA\t24");
        Files.write(cohort, rows);
        fit(2, "ambiguous");
    }

    @Test void rejectsInvalidCodingAndIncompatibleOptions() throws IOException {
        scan(2, "coding", CONTRASTS, "logistic", "1/2", "exclude", true);
        scan(2, "implicit", CONTRASTS, "logistic", null, "exclude", true);
        scan(2, "linear", CONTRASTS, "linear", null, "exclude", true);
        scan(2, "strata", CONTRASTS, "logistic", "0/1", "exclude", true, "--stratify", "group");
    }

    @Test void rejectsMalformedRowsPairsAndHeader() throws IOException {
        var original = Files.readAllLines(cohort);
        for (String error : List.of("duplicate", "absent", "unknown", "header", "width", "dotCovariate", "invalid")) {
            var rows = new ArrayList<>(original);
            switch (error) {
                case "duplicate" -> rows.set(1, rows.get(2));
                case "absent" -> rows.remove(1);
                case "unknown" -> rows.set(1, rows.get(1).replace("s79", "s200"));
                case "header" -> rows.set(0, HEADER.replace("before11\tafter10", "after10\tbefore11"));
                case "width" -> rows.set(1, rows.get(1) + "\t.");
                case "dotCovariate" -> rows.set(N, "F\ts0\t0\t0\t0\t.\t21");
                case "invalid" -> rows.set(N, "F\ts0\t0\t0\t-9\t20\t21");
            }
            Files.write(cohort, rows);
            fit(2, error);
        }
    }

    @Test void lateFailureRollsBackAllPanelsAndMissingCohortSkips() throws IOException {
        Path bim = Path.of(prefix + ".bim");
        Files.writeString(bim, Files.readString(bim).replace("2 fixed", "X fixed"));
        fit(2, "rollback");
        Files.writeString(bim, Files.readString(bim).replace("X fixed", "2 fixed"));
        Files.delete(cohort);
        fit(3, "missing");
    }
}
