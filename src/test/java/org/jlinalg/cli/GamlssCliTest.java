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

final class GamlssCliTest {
    @TempDir Path dir;
    private int attempt;

    // Synthetic controls from R 4.6.1, gamlss 5.5-5, gamlss.dist 6.1-11, gamlss.cens 5.0-7.
    // With the design in data(), g = as.integer(factor(group)):
    // set.seed(432)
    // y = rnbinom(90, mu=exp(1.8+.16*g+.14*x-.3*z+.2*log(day)), size=exp(.35-.18*z))
    // t0 = round(exp(2.8+.07*x+.06*g+rnorm(90,sd=c(.32,.46,.6)[g])))
    // cap = sample(12:49,90,replace=TRUE)
    // time = pmin(t0,cap)
    // event = as.integer(t0<=cap)
    private static final int[] COUNTS = {
            1, 10, 11, 1, 17, 17, 9, 13, 11, 10, 7, 7, 7, 22, 1, 11, 18, 42, 7, 25, 57, 5, 4, 26, 36, 11, 26, 3, 82, 4,
            9, 51, 10, 2, 7, 17, 8, 11, 16, 45, 0, 11, 13, 11, 1, 7, 18, 7, 31, 9, 23, 2, 1, 4, 2, 27, 13, 9, 14, 6,
            34, 0, 6, 11, 15, 1, 1, 11, 12, 20, 19, 24, 24, 8, 7, 2, 9, 8, 5, 1, 10, 2, 17, 21, 10, 6, 5, 10, 8, 5};
    private static final int[] TIMES = {
            24, 16, 11, 13, 11, 11, 16, 27, 18, 12, 13, 30, 18, 24, 23, 16, 19, 7, 15, 21, 6, 7, 22, 12, 27, 13, 11, 22, 18, 11,
            18, 16, 10, 13, 12, 26, 12, 17, 43, 17, 15, 16, 16, 24, 24, 12, 21, 15, 16, 18, 20, 13, 16, 15, 14, 21, 21, 17, 11, 17,
            27, 24, 40, 12, 22, 15, 7, 32, 25, 17, 24, 26, 21, 19, 17, 16, 8, 17, 13, 15, 23, 15, 15, 16, 12, 26, 17, 11, 3, 10};
    private static final int[] EVENTS = {
            1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1,
            1, 0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 1, 0, 1, 0, 1, 0,
            1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1};

    private static String data() {
        var table = new StringBuilder("id\tgroup\tx\tz\tday\ty\ttime\tevent\n");
        for (int i = 1; i <= COUNTS.length; i++) {
            table.append("row").append(i).append('\t').append("ABC".charAt((i - 1) % 3))
                    .append('\t').append((3 * i) % 11 - 5)
                    .append('\t').append(((7 * i) % 17 - 8) / 5.0)
                    .append('\t').append(1 + (7 * i) % 13)
                    .append('\t').append(COUNTS[i - 1])
                    .append('\t').append(TIMES[i - 1])
                    .append('\t').append(EVENTS[i - 1]).append('\n');
        }
        return table.toString();
    }

    private Path run(int exit, String op, String data, String... flags) throws Exception {
        String name = "trial" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of(op, "--input", input.toString(), "--out", out.toString(),
                "--response", op.equals("logno-rc") ? "time" : "y"));
        Collections.addAll(args, flags);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int actual = GamlssCli.run(args.toArray(String[]::new), stream, stream);
            String message = bytes.toString(UTF_8);
            assertEquals(exit, actual, message);
            if (exit != 0) {
                String tag = exit == 3 ? "SKIP3" : "FAIL2";
                assertTrue(message.contains(tag), message);
                for (String table : List.of("fit", "coefficients", "observations", "refits"))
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

    private static void fit(Path out, int residualDf, double deviance, double aic, double bic,
                            int iterations, String... keys) throws IOException {
        var row = one(out, "fit", keys);
        assertEquals(90, value(row, "n"));
        assertEquals(residualDf, value(row, "df"));
        assertEquals(90 - residualDf, value(row, "df_fit"));
        assertEquals(deviance, value(row, "deviance"), 2e-5);
        assertEquals(aic, value(row, "aic"), 2e-5);
        assertEquals(bic, value(row, "bic"), 2e-5);
        assertEquals(iterations, value(row, "iterations"));
        assertEquals("true", row.get("converged"));
    }

    // Compare against summary(model, save=TRUE)$coef.table. The numerical observed
    // Hessian is less precise than the coefficient estimates. Compare tiny P values on log scale.
    private static void inference(Map<String,String> row, int residualDf, double... expected) {
        assertEquals(residualDf, value(row, "df"));
        assertEquals(expected[0], value(row, "estimate"), 1e-5, row.toString());
        assertEquals(expected[1], value(row, "std_error"), 2e-5, row.toString());
        assertEquals(expected[2], value(row, "statistic"), 5e-4 * Math.max(1, Math.abs(expected[2])), row.toString());
        assertEquals(Math.log(expected[3]), Math.log(value(row, "p_value")), .005, row.toString());
    }

    private static void coefficients(Path out, int muTerms, double[][] expected) throws IOException {
        assertEquals(expected.length, rows(out, "coefficients").size());
        for (int i = 0; i < expected.length; i++) {
            var row = one(out, "coefficients", "parameter", i < muTerms ? "mu" : "sigma",
                    "index", Integer.toString(1 + (i < muTerms ? i : i - muTerms)));
            assertFalse(row.get("term").isBlank());
            inference(row, 90 - expected.length, expected[i]);
        }
    }

    private static void observations(Path out, double[] mu, double[] sigma) throws IOException {
        assertEquals(90, rows(out, "observations").size());
        int[] indices = {1, 2, 3, 9, 42, 90};
        for (int i = 0; i < indices.length; i++) {
            var row = one(out, "observations", "index", Integer.toString(indices[i]));
            assertEquals(mu[i], value(row, "mu"), 2e-5, row.toString());
            if (sigma == null) assertEquals("NA", row.get("sigma"));
            else assertEquals(sigma[i], value(row, "sigma"), 2e-5, row.toString());
        }
    }

    @Test void interceptOnlyUsesSeparateMeanAndDispersionScales() throws Exception {
        var nbi = run(0, "nbi", data());
        var poisson = run(0, "poisson", data());
        fit(nbi, 88, 649.4246250189965, 653.4246250189965, 658.424244359657, 2);
        coefficients(nbi, 1, new double[][] {
                {2.58859910835, 0.0958782562969, 26.9988129564, 2.36374153896e-44},
                {-0.284736371026, 0.158669141946, -1.7945289647, 0.0761625939827}
        });
        fit(poisson, 89, 1307.773543116399, 1309.773543116399, 1312.273352786729, 2);
        coefficients(poisson, 1, new double[][] {
                {2.58859910835, 0.0288915950171, 89.5969608742, 5.11723901474e-89}
        });
        var row = one(nbi, "observations", "index", "1");
        assertEquals(13.311111111111, value(row, "mu"), 1e-6);
        assertEquals(.75221253320, value(row, "sigma"), 1e-6);
        assertEquals(value(row, "mu"), value(one(poisson, "observations", "index", "1"), "mu"), 1e-6);
    }

    @Test void overdispersedNbiAllowsSeparateSigmaRegression() throws Exception {
        // gamlss(y ~ group + x, sigma.formula=~z, family=NBI(), data=d)
        var out = run(0, "nbi", data(), "--id", "id", "--group", "group", "--reference", "A",
                "--predictors", "x", "--sigma-predictors", "z");
        fit(out, 84, 621.7820350137017, 633.7820350137017, 648.7808930356833, 4);
        coefficients(out, 4, new double[][] {
                {2.40056019027, 0.1474401566, 16.2815900744, 1.03048936869e-27},
                {0.324538462887, 0.20248148988, 1.60280558524, 0.112731486341},
                {0.0339592289039, 0.208565193654, 0.162823088114, 0.871048799924},
                {0.135786176058, 0.0262422125375, 5.17434175431, 0.0000015332379883},
                {-0.613989243908, 0.173131807048, -3.54636882949, 0.000641671096528},
                {0.303278797065, 0.18856986579, 1.60830997993, 0.111519644168}
        });
        observations(out,
                new double[] {8.40635391324, 17.4769842433, 19.6418820044, 11.4103338078, 11.4103338078, 13.0698179047},
                new double[] {0.509337201532, 0.778758193622, 0.42459806729, 0.689791289414, 0.451149493988, 0.353957099941});
    }

    @Test void poissonUsesLogPredictorWithNumericAndGroupTerms() throws Exception {
        // gamlss(y ~ group + x + z + log(day), family=PO(), data=d)
        var out = run(0, "poisson", data(), "--predictors", "x,z", "--log-predictors", "day",
                "--group", "group", "--reference", "A");
        fit(out, 84, 1009.098131745512, 1021.098131745512, 1036.096989767494, 2);
        assertEquals(List.of("(Intercept)", "group:B", "group:C", "x", "z", "log(day)"),
                rows(out, "coefficients").stream().sorted(Comparator.comparingInt(r -> Integer.parseInt(r.get("index"))))
                        .map(r -> r.get("term")).toList());
        coefficients(out, 6, new double[][] {
                {1.82141964085, 0.10465848123, 17.4034595138, 1.35449765186e-29},
                {0.319146962253, 0.072088975882, 4.42712576158, 0.0000285295809658},
                {0.140524915925, 0.0737121354115, 1.90640136987, 0.0600175316144},
                {0.150498948902, 0.00983897597319, 15.2962004697, 5.27985289827e-26},
                {-0.113250673278, 0.0292757469809, -3.86841276338, 0.000215505191937},
                {0.275563177208, 0.0463137846784, 5.94991705215, 5.97794897595e-8}
        });
        observations(out,
                new double[] {8.29862132633, 10.4454928946, 26.0499298833, 12.8853729685, 13.9484605357, 16.5637344119},
                null);
    }

    @Test void rightCensoredLogNormalRelevelsBothMuAndSigma() throws Exception {
        // gen.cens("LOGNO", type="right")
        // gamlss(Surv(time,event) ~ group + x, sigma.formula=~group, family=LOGNOrc(), data=d)
        // There are 28, 22 and 20 events for A, B and C respectively.
        var out = run(0, "logno-rc", data(), "--event", "event", "--group", "group", "--reference", "A",
                "--sigma-group", "true", "--predictors", "x", "--refit-all", "true", "--id", "id");
        assertEquals(3, rows(out, "fit").size());
        for (String level : List.of("A", "B", "C"))
            fit(out, 83, 483.3152603013074, 497.3152603013074, 514.8139279936192, 4, "reference", level);
        coefficients(out, 4, new double[][] {
                {2.72900867126, 0.0507665991389, 53.7559875498, 2.83810694322e-66},
                {0.216281648259, 0.107500316964, 2.01191637725, 0.0474726199912},
                {0.244430676711, 0.134196748285, 1.82143516765, 0.0721435547836},
                {0.0468380698097, 0.0134147550101, 3.49153374581, 0.000772146511732},
                {-1.29726379783, 0.133294513427, -9.73231203949, 2.24527618991e-15},
                {0.564572256283, 0.201130092979, 2.80700042406, 0.00623016272942},
                {0.814986533175, 0.213054013968, 3.82525782076, 0.000252035574665}
        });
        observations(out,
                new double[] {2.63533253164, 2.99212838933, 3.16079162721, 2.97343934797, 2.97343934797, 3.02027741778},
                new double[] {0.273278516245, 0.480613656028, 0.617375861529, 0.617375861529, 0.617375861529, 0.617375861529});

        // Independent R fits after relevel(group, ref=r) for r = "B", "C".
        assertEquals(21, rows(out, "refits").size());
        inference(one(out, "refits", "reference", "A", "parameter", "mu", "index", "1"),
                83, 2.72900867126, .05076659914, 53.75598755, 2.83810694e-66);
        inference(one(out, "refits", "reference", "B", "parameter", "mu", "index", "3"),
                83, .02814903072, .15628509627, .18011334026, .85750261481);
        inference(one(out, "refits", "reference", "C", "parameter", "sigma", "index", "3"),
                83, -.25041428571, .22447195115, -1.11557049523, .26782552238);
    }

    @Test void selectingAnotherReferenceChangesTheContrastsButPreservesTheFittedMean() throws Exception {
        // Refit the same NBI model after d$group = relevel(d$group, ref="C").
        var out = run(0, "nbi", data(), "--group", "group", "--reference", "C",
                "--predictors", "x", "--sigma-predictors", "z");
        fit(out, 84, 621.7820350137017, 633.7820350137017, 648.7808930356833, 4);
        coefficients(out, 4, new double[][] {
                {2.43451941917, 0.144995717736, 16.7902849628, 1.41734099357e-28},
                {-0.0339592289039, 0.208565193826, -0.16282308798, 0.871048800029},
                {0.290579233983, 0.209712018208, 1.38561078409, 0.169533824412},
                {0.135786176058, 0.0262422125377, 5.17434175426, 0.00000153323798864},
                {-0.613989243908, 0.173131807048, -3.54636882949, 0.000641671096533},
                {0.303278797065, 0.188569865815, 1.60830997972, 0.111519644213}
        });
        assertEquals(8.40635391324, value(one(out, "observations", "index", "1"), "mu"), 2e-5);
    }

    @Test void countFamiliesRejectZeroOnlyFractionalAndNegativeCounts() throws Exception {
        for (String op : List.of("poisson", "nbi")) {
            for (String count : List.of("1.5", "-1", "NA", "NaN", "Infinity", ""))
                run(2, op, "y\tx\n3\t1\n" + count + "\t2\n8\t3\n2\t4\n12\t5\n");
            run(2, op, "y\n0\n0\n0\n0\n0\n");
        }
    }

    @Test void rejectsDuplicateHeadersIdentifiersAndMissingPredictors() throws Exception {
        run(2, "nbi", data().replace("x\tz", "x\tx"), "--predictors", "x");
        run(2, "poisson", data().replace("row2\t", "row1\t"), "--id", "id");
        run(2, "nbi", data(), "--predictors", "absent");
        run(2, "nbi", data(), "--predictors", "day", "--log-predictors", "day");
        run(2, "logno-rc", data(), "--event", "time");
        run(2, "nbi", data().replace("row1\tA\t-2\t", "row1\tA\tNA\t"), "--predictors", "x");
        run(2, "nbi", data().replace("row1\tA\t", "row1\t\t"), "--group", "group");
        run(2, "poisson", data(), "--group", "group", "--reference", "unknown");
        run(2, "poisson", "y\tday\n1\t1\n2\t2\n3\t0\n4\t4\n", "--log-predictors", "day");
    }

    @Test void deficientMeanAndDispersionDesignsFail() throws Exception {
        String singular = "y\tx\tz\n1\t1\t2\n20\t2\t4\n0\t3\t6\n17\t4\t8\n8\t5\t10\n3\t6\t12\n";
        run(2, "poisson", singular, "--predictors", "x,z");
        run(2, "nbi", singular, "--sigma-predictors", "x,z");
    }

    @Test void survivalTimesAndCensoringIndicatorsMustBeExplicitAndValid() throws Exception {
        run(2, "logno-rc", data());
        for (String pair : List.of("0\t1", "-1\t0", "NA\t1", "3\t2", "3\t-1", "3\t0.5", "3\tNA"))
            run(2, "logno-rc", "time\tevent\n3\t1\n7\t1\n" + pair + "\n5\t0\n9\t1\n", "--event", "event");
    }

    @Test void unavailableInputsAndInsufficientResidualDegreesOfFreedomSkip() throws Exception {
        run(3, "nbi", null);
        run(3, "logno-rc", null, "--event", "event");
        run(3, "poisson", "y\tx\n3\t1\n5\t2\n", "--predictors", "x");
        run(3, "nbi", "y\n1\n9\n");
    }

    @Test void allCensoredOrNoEventsInOneGroupSkipsWithoutPublishingTables() throws Exception {
        run(3, "logno-rc", "time\tevent\n1\t0\n2\t0\n3\t0\n4\t0\n", "--event", "event");
        String table = "time\tevent\tgroup\n1\t1\tA\n2\t1\tA\n3\t0\tB\n4\t1\tA\n5\t0\tB\n6\t0\tB\n";
        run(3, "logno-rc", table, "--event", "event", "--group", "group", "--reference", "A");
    }
}
