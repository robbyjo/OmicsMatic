/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class FamilyFitCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final String PED = "FID\tIID\tfather\tmother\tsex\n";
    private static final String PHENO = "FID\tIID\tsample\tage\tbmi\tbody_fat\twhr\tGlucose\tHDL_cholesterol\tTotal_cholesterol\n";
    private static final List<String> TRAITS = List.of("bmi", "body_fat", "whr", "Glucose",
            "HDL_cholesterol", "Total_cholesterol");
    private static final int[] AGES = {24, 31, 38, 49};
    private static final int FAMILIES = 32;
    private static final int N = FAMILIES * AGES.length;

    private Path input(String name, String data) throws IOException {
        Path file = dir.resolve(attempt + "-" + name + ".tsv");
        if (data != null) Files.writeString(file, data);
        return file;
    }

    private Path run(int expected, String pedigree, String phenotypes, String... options) throws Exception {
        Path out = dir.resolve("out" + (++attempt));
        var args = new ArrayList<>(List.of("--pedigree", input("ped", pedigree).toString(), "--out", out.toString()));
        if (phenotypes != null) {
            args.add("--phenotypes");
            args.add(input("traits", phenotypes).toString());
        }
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int code = FamilyFitCli.run(args.toArray(String[]::new), stream, stream);
            String message = log.toString(UTF_8);
            assertEquals(expected, code, message);
            if (code != 0) {
                String tag = code == 3 ? "SKIP3" : "FAIL2";
                assertTrue(message.contains(tag), message);
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
                assertFalse(Files.exists(out.resolve("residuals.tsv")));
            }
        }
        return out;
    }

    private static Map<String, Map<String, String>> table(Path dir, String name, String... keys) throws IOException {
        var result = new LinkedHashMap<String, Map<String, String>>();
        var format = CSVFormat.DEFAULT.builder().setDelimiter('\t').setHeader().setSkipHeaderRecord(true).get();
        try (var reader = Files.newBufferedReader(dir.resolve(name + ".tsv"));
             var parser = format.parse(reader)) {
            for (var row : parser) {
                assertTrue(row.isConsistent());
                String key = String.join("/", Arrays.stream(keys).map(row::get).toList());
                assertNull(result.put(key, row.toMap()), "Duplicate " + name + " row " + key);
            }
        }
        return result;
    }

    private static double number(Map<String, String> row, String field) {
        double value = Double.parseDouble(row.get(field));
        assertTrue(Double.isFinite(value), row.toString());
        return value;
    }

    private static String pedigree() {
        var p = new StringBuilder(PED);
        for (int f = 0; f < FAMILIES; f++) {
            String family = "F" + f + "\t";
            // Children precede parents and local identifiers repeat across families.
            for (int k = 0; k < AGES.length; k++)
                p.append(family).append("C").append(k).append("\tdad\tmom\t").append(1 + k % 2).append('\n');
            p.append(family).append("dad\t0\t0\t1\n").append(family).append("mom\t0\t0\t2\n");
        }
        return p.toString();
    }

    private static int shared(int f) { return (f & 1) == 0 ? 1 : -1; }
    private static int within(int f, int k) { return ((f / 2 + k) & 1) == 0 ? 1 : -1; }

    private static String phenotypes(boolean familySignal) {
        var p = new StringBuilder(PHENO);
        // The unphenotyped parents must still contribute to sibling relatedness.
        for (int f = FAMILIES - 1; f >= 0; f--) {
            for (int k = 0; k < AGES.length; k++) {
                int age = AGES[k], sex2 = k % 2;
                int d = (familySignal ? shared(f) : 0) + within(f, k);
                p.append("F").append(f).append("\tC").append(k).append("\tS").append(f).append('_').append(k)
                        .append('\t').append(age)
                        .append('\t').append(Math.exp(3 + .005 * age + .08 * sex2 + .03 * d))
                        .append('\t').append(20 + .1 * age + 1.2 * sex2 + d)
                        .append('\t').append(.8 + .001 * age + .02 * sex2 + .02 * d)
                        .append('\t').append(5 + .006 * age + .25 * sex2 + .15 * d)
                        .append('\t').append(1.2 + .002 * age + .1 * sex2 + .08 * d)
                        .append('\t').append(4 + .01 * age + .3 * sex2 + .15 * d).append('\n');
            }
        }
        return p.toString();
    }

    private static String change(String data, String sample, String field, String value) {
        String[] rows = data.split("\n");
        int column = Arrays.asList(rows[0].split("\t")).indexOf(field);
        for (int i = 1; i < rows.length; i++) {
            String[] cells = rows[i].split("\t", -1);
            if (!cells[2].equals(sample)) continue;
            cells[column] = value;
            rows[i] = String.join("\t", cells);
            return String.join("\n", rows) + "\n";
        }
        throw new AssertionError("No test sample " + sample);
    }

    @Test void kinshipAndRelationshipPreserveFamilyScopeOrderAndFounderZeros() throws Exception {
        var out = run(0, PED + "B\tc\td\tm\t1\nB\td\t0\t0\t1\nB\tm\t0\t0\t2\n"
                + "B\ts\td\tm\t2\nA\tc\t0\t0\t0\n", null);
        var pairs = table(out, "kinship", "FID", "IID1", "IID2");
        assertEquals(List.of("B/c/c", "B/c/d", "B/c/m", "B/c/s", "B/d/d", "B/d/m", "B/d/s",
                "B/m/m", "B/m/s", "B/s/s", "A/c/c"), List.copyOf(pairs.keySet()));
        for (String id : pairs.keySet()) {
            var row = pairs.get(id);
            double k = id.equals("B/d/m") ? 0 : row.get("IID1").equals(row.get("IID2")) ? .5 : .25;
            assertEquals(k, number(row, "kinship"), 1e-15);
            assertEquals(2 * k, number(row, "relationship"), 1e-15);
        }
    }

    @Test void inbreedingRaisesTheDiagonalAboveOneHalf() throws Exception {
        var out = run(0, PED + "F\tchild\ta\tb\t2\nF\ta\tp\tq\t1\nF\tb\tp\tq\t2\n"
                + "F\tp\t0\t0\t1\nF\tq\t0\t0\t2\n", null);
        var row = table(out, "kinship", "FID", "IID1", "IID2").get("F/child/child");
        assertEquals(.625, number(row, "kinship"), 1e-15);
        assertEquals(1.25, number(row, "relationship"), 1e-15);
    }

    @Test void incompleteForeignAndIncorrectlySexedParentsFail() throws Exception {
        String child = PED + "F\tc\td\tm\t1\nF\tm\t0\t0\t2\n";
        run(2, child, null);
        run(2, child + "G\td\t0\t0\t1\n", null);
        run(2, child + "F\td\t0\t0\t2\n", null);
        run(2, child.replace("\td\tm\t", "\t0\tm\t"), null);
    }

    @Test void duplicateIndividualsAndAncestryCyclesFail() throws Exception {
        run(2, PED + "F\ta\t0\t0\t1\nF\ta\t0\t0\t2\n", null);
        run(2, PED + "F\ta\tb\tm\t1\nF\tb\ta\tm\t1\nF\tm\t0\t0\t2\n", null);
    }

    @Test void balancedSibshipsGiveKnownLogBmiFitAndConditionalResiduals() throws Exception {
        var out = run(0, pedigree(), phenotypes(true));
        var summary = table(out, "summary", "trait");
        assertEquals(new HashSet<>(TRAITS), summary.keySet());
        for (var row : summary.values()) {
            assertEquals(N, Integer.parseInt(row.get("n")));
            assertEquals("OK", row.get("status"));
            assertEquals("ml", row.get("method").toLowerCase(Locale.ROOT));
            assertEquals("relationship", row.get("scale").toLowerCase(Locale.ROOT));
        }
        var coefs = table(out, "coefficients", "trait", "term");
        assertEquals(3 * TRAITS.size(), coefs.size());
        assertEquals(3, number(coefs.get("bmi/intercept"), "estimate"), 1e-7);
        assertEquals(.005, number(coefs.get("bmi/age"), "estimate"), 1e-8);
        assertEquals(.08, number(coefs.get("bmi/sex2"), "estimate"), 1e-7);
        var rows = table(out, "residuals", "trait", "FID", "IID");
        assertEquals(N * TRAITS.size(), rows.size());
        // For A with unit diagonal and 0.5 off diagonal, the ML covariance eigenvalues
        // for family means and contrasts are 4 and 4/3 in disturbance units.
        // Residual variance is 2/3, hence random-effect shrinkage 5/6 and 1/2.
        double sum = 0, sumSq = 0;
        for (int f = 0; f < FAMILIES; f++) {
            for (int k = 0; k < AGES.length; k++) {
                var row = rows.get("bmi/F" + f + "/C" + k);
                assertEquals("S" + f + "_" + k, row.get("sample"));
                double fixed = 3 + .005 * AGES[k] + .08 * (k % 2);
                double observed = fixed + .03 * (shared(f) + within(f, k));
                double random = .03 * (5.0 / 6 * shared(f) + .5 * within(f, k));
                assertEquals(observed, number(row, "observed"), 1e-10);
                assertEquals(fixed, number(row, "fixed"), 1e-7);
                assertEquals(random, number(row, "random"), 2e-6);
                assertEquals(observed - fixed - random, number(row, "residual"), 2e-6);
                double z = number(row, "z");
                sum += z;
                sumSq += z * z;
            }
        }
        assertEquals(0, sum, 1e-7);
        assertEquals(N - 1, sumSq, 1e-7);
    }

    @Test void methodsQuadraticFitIsInvariantToKinshipUnitChoice() throws Exception {
        var a = run(0, pedigree(), phenotypes(true), "--profile", "methods", "--method", "reml",
                "--scale", "relationship");
        var b = run(0, pedigree(), phenotypes(true), "--profile", "methods", "--method", "reml",
                "--scale", "kinship");
        var summary = table(b, "summary", "trait");
        var ca = table(a, "coefficients", "trait", "term");
        var cb = table(b, "coefficients", "trait", "term");
        assertEquals(4 * TRAITS.size(), ca.size());
        assertEquals(ca.keySet(), cb.keySet());
        for (String trait : TRAITS) {
            assertEquals("reml", summary.get(trait).get("method").toLowerCase(Locale.ROOT));
            assertEquals("kinship", summary.get(trait).get("scale").toLowerCase(Locale.ROOT));
            assertTrue(cb.containsKey(trait + "/age_sq"));
        }
        for (String key : ca.keySet()) {
            assertEquals(number(ca.get(key), "estimate"), number(cb.get(key), "estimate"), 1e-6, key);
            assertEquals(number(ca.get(key), "se"), number(cb.get(key), "se"), 1e-5, key);
        }
        var ra = table(a, "residuals", "trait", "sample");
        var rb = table(b, "residuals", "trait", "sample");
        assertEquals(N * TRAITS.size(), ra.size());
        assertEquals(ra.keySet(), rb.keySet());
        for (String key : ra.keySet()) {
            for (String name : List.of("fixed", "random", "residual", "z"))
                assertEquals(number(ra.get(key), name), number(rb.get(key), name), 1e-5, key + "/" + name);
        }
    }

    @Test void bodyFiltersAndManualExclusionsAreJointAndStaySeparateFromBlood() throws Exception {
        String p = change(phenotypes(true), "S0_0", "bmi", "16.99");
        p = change(p, "S1_1", "body_fat", "50.01");
        p = change(p, "S2_2", "whr", "1.5");
        p = change(p, "S4_0", "Glucose", "1000");
        p = change(p, "S5_0", "HDL_cholesterol", "NA");
        p = change(p, "S6_0", "age", "NA");
        p = change(p, "S7_0", "bmi", "17");
        p = change(p, "S8_0", "body_fat", "8");
        p = change(p, "S9_0", "body_fat", "50");
        p = change(p, "S10_0", "bmi", "50");
        Path exclusions = input("exclude", "FID\tIID\nF3\tC3\n");
        var out = run(0, pedigree(), p, "--exclude", exclusions.toString());
        var summary = table(out, "summary", "trait");
        var screening = table(out, "screening", "trait", "sample");
        var rows = table(out, "residuals", "trait", "sample");
        for (String trait : TRAITS) {
            var dropped = new HashSet<>(Set.of("S6_0"));
            if (TRAITS.indexOf(trait) < 3) dropped.addAll(List.of("S0_0", "S1_1", "S2_2", "S3_3"));
            if (trait.equals("Glucose")) dropped.add("S4_0");
            if (trait.equals("HDL_cholesterol")) dropped.add("S5_0");
            assertEquals(N - dropped.size(), Integer.parseInt(summary.get(trait).get("n")), trait);
            for (int f = 0; f < FAMILIES; f++) {
                for (int k = 0; k < AGES.length; k++) {
                    String sample = "S" + f + "_" + k;
                    String key = trait + "/" + sample;
                    boolean included = !dropped.contains(sample);
                    assertEquals(included, "INCLUDED".equals(screening.get(key).get("reason")), key);
                    assertEquals(included, rows.containsKey(key), key);
                }
            }
        }
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void zeroFamilySignalIsReportedAsABoundary() throws Exception {
        var out = run(0, pedigree(), phenotypes(false));
        assertEquals("BOUNDARY_ZERO", table(out, "summary", "trait").get("bmi").get("status"));
        var row = table(out, "residuals", "trait", "sample").get("bmi/S0_0");
        assertEquals(0, number(row, "random"), 1e-7);
        assertEquals(.03, number(row, "residual"), 1e-7);
    }

    @Test void malformedPhenotypesAndUnusableSampleIdsFail() throws Exception {
        String p = phenotypes(true);
        run(2, pedigree(), change(p, "S0_0", "sample", ""));
        run(2, pedigree(), change(p, "S0_0", "sample", "S1_3"));
        run(2, pedigree(), change(p, "S0_1", "age", "bad"));
        run(2, pedigree(), p.replace("Total_cholesterol", "Total"));
    }

    @Test void missingFilesAndAllTraitsIneligibleSkipWithoutResiduals() throws Exception {
        run(3, null, null);
        run(3, pedigree(), null, "--phenotypes", dir.resolve("absent.tsv").toString());
        run(3, pedigree(), PHENO + "F0\tC0\tS0_0\t24\tNA\tNA\tNA\tNA\tNA\tNA\n");
    }

    @Test void genericTraitPreservesOriginalUnitsAndWritesTheCorrectSampleIds() throws Exception {
        String p = change(phenotypes(true), "S0_0", "body_fat", "NA");
        var out = run(0, pedigree(), p, "--trait", "bmi");
        var got = table(out, "residuals", "sample");
        assertEquals(N, got.size());
        assertEquals(Math.exp(3 + .005 * 24 + .06), number(got.get("S0_0"), "observed"), 1e-10);
        var lines = Files.readAllLines(out.resolve("outcome.phen"));
        assertEquals(N + 1, lines.size());
        assertEquals("FID IID bmi", lines.get(0));
        for (var line : lines.subList(1, lines.size())) {
            String[] cells = line.split(" ");
            assertEquals(cells[0], cells[1]);
            assertEquals(number(got.remove(cells[0]), "z"), Double.parseDouble(cells[2]));
        }
        assertTrue(got.isEmpty());
        run(2, pedigree(), p, "--trait", "age");
        run(2, pedigree(), p, "--trait", "whr", "--exclude", input("bad", "FID\tIID\nF3\tC3\n").toString());
    }

    @Test void partialFitExplainsMissingOutputAndRejectsFlatDesign() throws Exception {
        String p = phenotypes(true);
        for (int f = 0; f < FAMILIES; f++)
            for (int k = 0; k < AGES.length; k++) p = change(p, "S" + f + "_" + k, "Glucose", "NA");
        var out = run(0, pedigree(), p);
        assertEquals("SKIPPED", table(out, "summary", "trait").get("Glucose").get("status"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIPPED Glucose"));
        assertFalse(Files.exists(out.resolve("Glucose_res.phen")));
        assertTrue(Files.exists(out.resolve("bmi_res.phen")));
        run(3, pedigree(), p.replaceAll("\\t(24|31|38|49)\\t", "\t35\t"));
    }
}
