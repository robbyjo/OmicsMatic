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

final class PsychCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final List<String> TRAITS = List.of("A", "B", "C", "D", "E", "F");
    // R 4.6.1, psych 2.4.6.26, GPArotation 2026.8-2. Full binary64 input, 300 observations.
    // set.seed(31); u <- rnorm(300); v <- .39*u + sqrt(1-.39^2)*rnorm(300)
    // S <- cor(cbind(.85*u,.55*u,.71*u+.13*v,.87*v,.59*v,.58*v+.11*u)
    //          + matrix(rnorm(1800,sd=.60),nrow=300))
    private static final String CORR = """
            trait\tA\tB\tC\tD\tE\tF
            A\t1\t0.5098559817658026\t0.65936434973281843\t0.2396332115733398\t0.29507108741420973\t0.33608737416340811
            B\t0.5098559817658026\t1\t0.51298559527666043\t0.14636625349350316\t0.1325606342825256\t0.20564050868106884
            C\t0.65936434973281843\t0.51298559527666043\t1\t0.35642237514497083\t0.32172564460182429\t0.37054779199839083
            D\t0.2396332115733398\t0.14636625349350316\t0.35642237514497083\t1\t0.58320657666445208\t0.5837076398864488
            E\t0.29507108741420973\t0.1325606342825256\t0.32172564460182429\t0.58320657666445208\t1\t0.53225666624483081
            F\t0.33608737416340811\t0.20564050868106884\t0.37054779199839083\t0.5837076398864488\t0.53225666624483081\t1
            """;

    private Path run(int exit, String op, String data, String... flags) throws Exception {
        String name = "trial" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of(op, "--input", input.toString(), "--out", out.toString()));
        Collections.addAll(args, flags);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int actual = PsychCli.run(args.toArray(String[]::new), stream, stream);
            String message = bytes.toString(UTF_8);
            assertEquals(exit, actual, message);
            if (exit != 0) {
                String tag = exit == 3 ? "SKIP3" : "FAIL2";
                assertTrue(message.contains(tag), message);
                for (String table : List.of("fit", "kmo", "eigenvalues", "loadings", "phi", "rho",
                        "coefficients", "bootstrap", "summary"))
                    assertFalse(Files.exists(out.resolve(table + ".tsv")), table);
                if (Files.isRegularFile(out.resolve("WARNINGS.md")))
                    assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            }
        }
        return out;
    }

    private static List<Map<String,String>> rows(Path out, String name) throws IOException {
        var result = new ArrayList<Map<String,String>>();
        var tsv = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var input = Files.newBufferedReader(out.resolve(name + ".tsv")); var parser = tsv.parse(input)) {
            for (var row : parser) {
                assertTrue(row.isConsistent());
                result.add(row.toMap());
            }
        }
        return result;
    }

    private static Map<String,String> one(Path out, String table, String... keys) throws IOException {
        var selected = rows(out, table);
        for (int i = 0; i < keys.length; i += 2) {
            String key = keys[i], wanted = keys[i + 1];
            selected.removeIf(r -> !wanted.equals(r.get(key)));
        }
        assertEquals(1, selected.size(), table + " " + Arrays.toString(keys));
        return selected.get(0);
    }

    private static double value(Map<String,String> row, String name) {
        double x = Double.parseDouble(row.get(name));
        assertTrue(Double.isFinite(x), row.toString());
        return x;
    }

    @Test void kmoMatchesBothPsychVersionsAndStandardizesCovariances() throws Exception {
        // psych::KMO(S) in both 2.1.9 and 2.4.6.26.
        double[] expected = {.765130015710209, .734613546950985, .798816214341493, .753256781197014,
                .733356296732957, .784887759049575, .807740761747319};
        var cov = new StringBuilder("id\tA\tB\tC\tD\tE\tF\n");
        int i = 0;
        for (var row : CORR.lines().skip(1).toList()) {
            String[] s = row.split("\t");
            cov.append(s[0]);
            i++;
            for (int j = 1; j < s.length; j++) cov.append('\t').append(Double.parseDouble(s[j]) * (i * j));
            cov.append('\n');
        }
        for (String data : List.of(CORR, cov.toString())) {
            var out = run(0, "kmo", data);
            var kmo = rows(out, "kmo");
            assertEquals(7, kmo.size());
            for (int j = 0; j < expected.length; j++) {
                assertEquals(j == 0 ? "overall" : TRAITS.get(j - 1), kmo.get(j).get("trait"));
                assertEquals(expected[j], value(kmo.get(j), "msa"), 1e-10);
            }
        }
    }

    @Test void singleMaximumLikelihoodFactorHasUnitPhiAndUnrotatedStructure() throws Exception {
        var out = run(0, "fa", CORR, "--factors", "1", "--observations", "300", "--cutoff", "0.65");
        var fit = one(out, "fit");
        assertEquals(1, value(fit, "factors"));
        assertEquals(9, value(fit, "df"));
        assertEquals(.650172281423050, value(fit, "objective"), 1e-6);
        assertEquals(.160267245363326, value(fit, "RMSR"), 2e-5);
        assertEquals(.853425630348348, value(fit, "fit.off"), 2e-5);
        assertEquals(1, value(one(out, "phi"), "ML1"), 1e-10);
        double[] pattern = {.74913222513, .56781650140, .80784452892, .50122226545, .49336121170, .54668255129};
        assertEquals(6, rows(out, "loadings").size());
        double orientation = Math.signum(value(one(out, "loadings", "trait", "A"), "loading"));
        for (int i = 0; i < TRAITS.size(); i++) {
            var row = one(out, "loadings", "trait", TRAITS.get(i), "factor", "ML1");
            assertEquals(pattern[i], orientation * value(row, "loading"), 2e-4);
            assertEquals(value(row, "loading"), value(row, "structure"), 1e-10);
            assertEquals(Boolean.toString(pattern[i] >= .65), row.get("strong"));
        }
    }

    @Test void kaiserCountsTwoDimensionsAndObliminSeparatesPatternFromStructure() throws Exception {
        var out = run(0, "fa", CORR, "--factors", "kaiser");
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        var fit = one(out, "fit");
        assertEquals(2, value(fit, "factors"));
        assertEquals(4, value(fit, "df"));
        assertEquals(.017461050534925, value(fit, "objective"), 1e-6);
        assertEquals(.013487157497192, value(fit, "RMSR"), 2e-5);
        assertEquals(.998961971330920, value(fit, "fit.off"), 2e-5);
        double[] expected = {2.948457757035, 1.347462066042, .513437392486, .459933303405, .420113590364, .310595890668};
        assertEquals(6, rows(out, "eigenvalues").size());
        for (int i = 0; i < expected.length; i++) {
            var eigen = one(out, "eigenvalues", "rank", Integer.toString(i + 1));
            assertEquals(expected[i], value(eigen, "eigenvalue"), 1e-9);
            assertEquals(Boolean.toString(i < 2), eigen.get("selected"));
        }
        // Column signs and order can change between eigensolvers. Align to the primary A and D loadings.
        var loadings = rows(out, "loadings");
        assertEquals(12, loadings.size());
        String[] factors = new String[2];
        double[] signs = new double[2];
        for (int i = 0; i < 2; i++) {
            var anchor = one(out, "loadings", "trait", TRAITS.get(3 * i), "strong", "true");
            factors[i] = anchor.get("factor");
            signs[i] = Math.signum(value(anchor, "loading"));
        }
        assertEquals(Set.of("ML1", "ML2"), Set.of(factors));
        var phi = rows(out, "phi");
        assertEquals(2, phi.size());
        for (int j = 0; j < 2; j++) {
            var row = one(out, "phi", "factor", factors[j]);
            assertEquals(1, value(row, factors[j]), 1e-9);
            assertEquals(.454555048106, signs[0] * signs[1] * value(row, factors[1 - j]), 6e-4);
        }
        double[][] pattern = {{.81482502615, -.00859606202}, {.68361286982, -.10838941357},
                {.76681907656, .10391383832}, {-.04756929223, .83136506712}, {.01390146212, .71795204574},
                {.09511326523, .68280524037}};
        for (int i = 0; i < TRAITS.size(); i++) {
            for (int j = 0; j < 2; j++) {
                var row = one(out, "loadings", "trait", TRAITS.get(i), "factor", factors[j]);
                double structure = pattern[i][j] + .454555048106 * pattern[i][1 - j];
                assertEquals(pattern[i][j], signs[j] * value(row, "loading"), 6e-4);
                assertEquals(structure, signs[j] * value(row, "structure"), 6e-4);
                assertEquals(Boolean.toString(Math.abs(pattern[i][j]) >= .30), row.get("strong"));
            }
        }
    }

    private static String rawData() {
        var data = new StringBuilder("X\tM\tY\tZ1\tZ2\n");
        for (int i = 1; i <= 60; i++) {
            int z1 = i % 7, z2 = (i * 9) % 11;
            int x = (i * 5) % 13 + z1 - 2 * z2;
            int m = 3 * x - 2 * z1 + z2 + (i * 17) % 29;
            int y = 2 * m - 4 * x + z1 + 3 * z2 + (i * 13) % 19;
            data.append(x).append('\t').append(m).append('\t').append(y).append('\t')
                    .append(z1).append('\t').append(z2).append('\n');
        }
        return data.toString();
    }

    @Test void mediationMatchesPsychBeforeAndAfterPartiallingOutTwoCovariates() throws Exception {
        // mediate(y="Y", x="X", m="M", z=z, data=d, plot=FALSE, n.iter=500), terms a,b,c,cprime,ab.
        var base = run(0, "mediate", rawData(), "--exposure", "X", "--mediator", "M", "--outcome", "Y");
        var adjusted = run(0, "mediate", rawData(), "--exposure", "X", "--mediator", "M", "--outcome", "Y",
                "--adjust", "Z1,Z2", "--iterations", "500", "--seed", "125");
        String[] terms = {"a", "b", "total", "direct", "indirect"};
        double[] unadjusted = {2.579825041006, 2.028098783195, .134773100055, -5.097366926466, 5.232140026521};
        double[] partial = {3.199702588492, 2.054038899987, 2.183653046363, -4.388660538789, 6.572313585151};
        for (int i = 0; i < terms.length; i++) {
            assertEquals(unadjusted[i], value(one(base, "coefficients", "term", terms[i]), "estimate"), 1e-9);
            assertEquals(partial[i], value(one(adjusted, "coefficients", "term", terms[i]), "estimate"), 1e-9);
        }
        // R Mersenne-Twister, Inversion, Rejection. Serial bootstrap with set.seed(125).
        var draws = rows(adjusted, "bootstrap");
        assertEquals(500, draws.size());
        assertEquals(7.2313727471675, value(draws.get(0), "indirect"), 1e-9);
        assertEquals(6.5526110503912, value(draws.get(9), "indirect"), 1e-9);
        assertEquals(6.4149800432872, value(draws.get(499), "indirect"), 1e-9);
        for (var row : draws) assertEquals(value(row, "product"), value(row, "indirect"), 1e-9);
        var summary = one(adjusted, "summary");
        assertEquals(60, value(summary, "n"));
        assertEquals(125, value(summary, "seed"));
        assertEquals(6.6415516347584, value(summary, "mean"), 1e-9);
        assertEquals(.6508636631148, value(summary, "sd"), 1e-9);
        assertEquals(5.4489108540105, value(summary, "lower"), 1e-9);
        assertEquals(7.9159535058021, value(summary, "upper"), 1e-9);
    }

    private static String ordinal(boolean missing) {
        // A x B has rows [10,5,0], [4,7,9]. B x C also contains zero cells.
        var text = new StringBuilder("A\tB\tC\n");
        for (int i = 1; i <= 35; i++) {
            int a = i <= 15 ? 1 : 2;
            int b = i <= 10 ? 1 : i <= 15 ? 2 : i <= 19 ? 1 : i <= 26 ? 2 : 3;
            int c = i <= 6 ? 1 : i <= 10 ? 3 : i <= 15 ? 2 : i <= 21 ? 3 : i <= 28 ? 2 : i <= 32 ? 1 : 2;
            text.append(missing && (i == 1 || i == 21) ? "NA" : Integer.toString(a)).append('\t')
                    .append(missing && (i == 4 || i == 31) ? "NA" : Integer.toString(b)).append('\t')
                    .append(missing && (i == 4 || i == 30) ? "NA" : Integer.toString(c)).append('\n');
        }
        return text.toString();
    }

    private static void correlation(Path out, String x, String y, double expected) throws IOException {
        var first = one(out, "rho", "trait", x);
        var second = one(out, "rho", "trait", y);
        assertEquals(1, value(first, x), 1e-10);
        assertEquals(value(first, y), value(second, x), 1e-10);
        assertEquals(expected, value(first, y), 1e-4);
    }

    @Test void ordinalCorrectionsDependOnTheSelectedCategoryCounts() throws Exception {
        // psych::polychoric(data, correct = delta) in releases 2.1.9 and 2.4.6.26.
        var mixed = run(0, "polychoric", ordinal(false));
        var uncorrected = run(0, "polychoric", ordinal(false), "--correct", "0");
        var equal = run(0, "polychoric", ordinal(false), "--columns", "B,C");
        assertEquals(3, rows(mixed, "rho").size());
        assertEquals(2, rows(equal, "rho").size());
        correlation(mixed, "A", "B", .709518808269);
        correlation(mixed, "A", "C", .211874224992);
        correlation(mixed, "B", "C", -.310331821917);
        correlation(uncorrected, "A", "B", .765036065186);
        correlation(uncorrected, "B", "C", -.381455755301);
        correlation(equal, "B", "C", -.381455755301);
    }

    @Test void ordinalMissingnessUsesAvailablePairs() throws Exception {
        var out = run(0, "polychoric", ordinal(true), "--columns", "A,B,C");
        correlation(out, "A", "B", .649981877818);
        correlation(out, "A", "C", .105145692135);
        correlation(out, "B", "C", -.264227262212);
    }

    @Test void malformedSingularAndMislabelledMatricesFailWithoutTables() throws Exception {
        String singular = "trait\tA\tB\tC\nA\t1\t1\t0\nB\t1\t1\t0\nC\t0\t0\t1\n";
        run(2, "kmo", singular);
        run(2, "fa", singular, "--factors", "1");
        run(2, "kmo", CORR.replace("trait\tA\tB", "trait\tA\tA"));
        run(2, "kmo", CORR.replace("\nC\t", "\nA\t"));
        run(2, "kmo", CORR.replace("trait\tA\tB", "trait\tB\tA"));
        run(2, "kmo", CORR.replaceFirst("0\\.5098559817658026", "0.1"));
        run(2, "kmo", CORR.replace("0.5098559817658026", "NA"));
        run(2, "kmo", CORR.replace("0.5098559817658026", "NaN"));
        run(2, "kmo", CORR.replace("0.5098559817658026", "Infinity"));
    }

    @Test void rejectsInvalidFactorOptionsAndUnknownOperations() throws Exception {
        run(2, "fa", CORR, "--factors", "0");
        run(2, "fa", CORR, "--factors", "7");
        run(2, "fa", CORR, "--factors", "unknown");
        run(2, "fa", CORR, "--factors", "1", "--cutoff", "-0.1");
        run(2, "fa", CORR, "--factors", "1", "--observations", "-2");
        run(2, "kmo", CORR, "--factors", "1");
        run(2, "unknown", CORR);
    }

    @Test void mediationRejectsSharedColumnsIncompleteDataAndCollinearity() throws Exception {
        for (String data : List.of(rawData().replace("X\tM\tY", "X\tM\tX"),
                rawData().replaceFirst("\n[^\\t]+", "\nNA"),
                rawData().replaceAll("\n([^\\t]+)\\t[^\\t]+\\t", "\n$1\t$1\t")))
            run(2, "mediate", data, "--exposure", "X", "--mediator", "M", "--outcome", "Y");
        run(2, "mediate", rawData(), "--exposure", "X", "--mediator", "M", "--outcome", "M");
        run(2, "mediate", rawData(), "--exposure", "X", "--mediator", "M", "--outcome", "Y", "--adjust", "Z1,Z1");
        run(2, "mediate", rawData(), "--exposure", "X", "--mediator", "M", "--outcome", "Y", "--iterations", "1");
    }

    @Test void ordinalDataRequireUniqueColumnsAndFiniteIntegerCategories() throws Exception {
        run(2, "polychoric", ordinal(false), "--columns", "B,B");
        run(2, "polychoric", ordinal(false), "--columns", "A,absent");
        run(2, "polychoric", ordinal(false).replaceFirst("\n1\t", "\n1.5\t"));
        run(2, "polychoric", ordinal(false).replace("A\tB\tC", "A\tA\tC"));
    }

    @Test void unavailableInputsAndInsufficientMediationObservationsSkip() throws Exception {
        for (String operation : List.of("kmo", "fa", "polychoric", "mediate"))
            run(3, operation, null);
        run(3, "mediate", "X\tM\tY\n1\t2\t3\n2\t3\t5\n", "--exposure", "X", "--mediator", "M", "--outcome", "Y");
    }
}
