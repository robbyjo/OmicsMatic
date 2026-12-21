/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScoreTrendCliTest {
    @TempDir Path tmp;
    private static final int N = 220, M = 110, B = 48;
    private static final List<String> PRODUCTS = List.of("effects.tsv", "covariance.tsv",
            "ratio-covariance.tsv", "bands.tsv", "trends.tsv", "comparison.tsv");

    private Path run(int status, String... options) throws IOException {
        Path dir = tmp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("score-trend"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out", dir.toString(), "--no-config", "--no-log"));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(status, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        assertFalse(Files.exists(dir.resolve("work")));
        if (status != 0) {
            String marker = status == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker), log::toString);
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(marker));
            for (String file : PRODUCTS) assertFalse(Files.exists(dir.resolve(file)), file);
        }
        return dir;
    }

    private static List<Map<String,String>> table(Path dir, String file) throws IOException {
        var lines = Files.readAllLines(dir.resolve(file));
        String[] header = lines.get(0).split("\t", -1);
        var rows = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(header.length, fields.length, line);
            var row = new LinkedHashMap<String,String>();
            for (int i = 0; i < header.length; i++) assertNull(row.put(header[i], fields[i]));
            rows.add(row);
        }
        return rows;
    }

    private static double number(Map<String,String> row, String field) {
        double value = Double.parseDouble(row.get(field));
        assertTrue(Double.isFinite(value), field);
        return value;
    }

    private Path data() throws IOException {
        var r = new Random(51017);
        var text = new StringBuilder("pheno\tpgs\tage\tsex");
        for (int j = 1; j <= 10; j++) text.append("\tPC").append(j);
        text.append('\n');
        for (int i = 0; i < N; i++) {
            int sex = i % 2;
            double age = 50 + 8 * r.nextGaussian();
            double pc1 = r.nextGaussian();
            double score = r.nextGaussian() + 0.4 * pc1 + 1.5 * sex;
            double trait = 0.85 * score + 0.55 * r.nextGaussian() + 0.015 * age - 2 * sex;
            text.append(trait).append('\t').append(score).append('\t').append(age)
                    .append('\t').append(sex).append('\t').append(pc1);
            for (int j = 2; j <= 10; j++) text.append('\t').append(r.nextGaussian());
            text.append('\n');
        }
        return Files.writeString(tmp.resolve("data.tsv"), text);
    }

    private Path draws(int invalid) throws IOException {
        var rng = new SplittableRandom(1);
        var text = new StringBuilder();
        for (int i = 0; i < B; i++) {
            for (int j = 0; j < M; j++) {
                if (j > 0) text.append('\t');
                int index = rng.nextInt(N) + 1;
                text.append(i == B - 1 && j == M - 1 && invalid >= 0 ? invalid : index);
            }
            text.append('\n');
        }
        return Files.writeString(tmp.resolve("indices.tsv"), text);
    }

    private Path study(String input, String scaling, String... sampling) throws IOException {
        var args = new ArrayList<>(List.of("r050", "--input", input, "--scaling", scaling,
                "--replicates", Integer.toString(B), "--m", Integer.toString(M)));
        args.addAll(List.of(sampling));
        return run(0, args.toArray(String[]::new));
    }

    @Test void studyGridRatiosBandsAndCovarianceRoundTrip() throws IOException {
        var dir = study(data().toString(), "paper", "--seed", "1");
        for (String name : PRODUCTS) assertTrue(Files.size(dir.resolve(name)) > 0, name);
        var rows = table(dir, "effects.tsv");
        assertEquals(20, rows.size());
        assertEquals("OLS", rows.get(0).get("tau"));
        double ols = number(rows.get(0), "slope");
        assertTrue(ols > 0.6 && ols < 1);
        for (int i = 1; i <= 19; i++) {
            var row = rows.get(i);
            assertEquals(i / 20.0, number(row, "tau"), 1e-12);
            double slope = number(row, "slope");
            assertEquals(slope * slope, number(row, "r2"), 1e-10);
            assertEquals(slope / ols, number(row, "ratio"), 1e-10);
            assertTrue(number(row, "se") > 0);
            assertTrue(number(row, "ratio_se") > 0);
            assertTrue(number(row, "lower") <= number(row, "upper"));
        }
        var bands = table(dir, "bands.tsv");
        assertEquals(19 * 5, bands.size());
        for (var row : bands) assertFalse(row.get("decision").isBlank());
        var gls = run(0, "gls", "--input", dir.resolve("effects.tsv").toString(),
                "--covariance", dir.resolve("covariance.tsv").toString());
        for (String file : List.of("trends.tsv", "comparison.tsv")) {
            assertFalse(table(gls, file).isEmpty());
            assertEquals(-1L, Files.mismatch(dir.resolve(file), gls.resolve(file)), file);
        }
    }

    @Test void explicitOneBasedDrawsReplayTheSeedAndExposeTheScalingDifference() throws IOException {
        String input = data().toString(), file = draws(-1).toString();
        var seeded = study(input, "paper", "--seed", "1");
        var replay = study(input, "paper", "--draws", file);
        for (String name : PRODUCTS) assertEquals(-1L, Files.mismatch(seeded.resolve(name), replay.resolve(name)), name);
        var archive = study(input, "zenodo", "--draws", file);
        var a = table(replay, "effects.tsv");
        var b = table(archive, "effects.tsv");
        // Zenodo shrinks the QR slopes alone, and the paper also scales the OLS variance.
        assertEquals(Math.sqrt((double) M / N) * number(b.get(0), "se"), number(a.get(0), "se"), 1e-12);
        for (int i = 1; i < 20; i++) {
            assertEquals(number(a.get(i), "slope"), number(b.get(i), "slope"), 1e-12);
            assertEquals(number(a.get(i), "se"), number(b.get(i), "se"), 1e-12);
        }
        assertNotEquals(-1L, Files.mismatch(replay.resolve("ratio-covariance.tsv"),
                archive.resolve("ratio-covariance.tsv")));
    }

    @Test void customBinaryAdjustmentGivesWithinGroupResidualCorrelation() throws IOException {
        Path input = data();
        var dir = run(0, "fit", "--input", input.toString(), "--covariates", "sex",
                "--replicates", "50", "--m", "120", "--lambda", "1.2,1.5", "--seed", "17");
        double[] sx = new double[2], sy = new double[2];
        double xx = 0, xy = 0, yy = 0;
        for (var row : table(tmp, input.getFileName().toString())) {
            double x = number(row, "pgs"), y = number(row, "pheno");
            int s = Integer.parseInt(row.get("sex"));
            sx[s] += x;
            sy[s] += y;
            xx += x * x;
            xy += x * y;
            yy += y * y;
        }
        for (int s = 0; s < 2; s++) {
            xx -= sx[s] * sx[s] / (N / 2);
            xy -= sx[s] * sy[s] / (N / 2);
            yy -= sy[s] * sy[s] / (N / 2);
        }
        var effects = table(dir, "effects.tsv");
        assertEquals(xy / Math.sqrt(xx * yy), number(effects.get(0), "slope"), 1e-10);
        assertEquals(38, table(dir, "bands.tsv").size());
    }

    @Test void unavailableInputsSkipWithWarnings() throws IOException {
        String missing = tmp.resolve("missing.tsv").toString();
        run(3, "fit", "--input", missing);
        run(3, "r050", "--input", data().toString(), "--draws", missing, "--replicates", "48", "--m", "110");
    }

    @Test void invalidCovariatesAndOneBasedDrawBoundsNeverPublishPartialTables() throws IOException {
        String input = data().toString();
        run(2, "fit", "--input", input, "--covariates", "unknown", "--replicates", "50");
        run(2, "fit", "--input", input, "--covariates", "age,age", "--replicates", "50");
        for (int index : new int[] {0, N + 1})
            run(2, "r050", "--input", input, "--draws", draws(index).toString(),
                    "--replicates", Integer.toString(B), "--m", Integer.toString(M));
    }

    @Test void zeroSpreadAcrossDrawsCannotProduceUsableTrendInference() throws IOException {
        var row = new StringJoiner("\t");
        for (int i = 1; i <= M; i++) row.add(Integer.toString(i));
        var repeated = Files.writeString(tmp.resolve("fixed.tsv"), (row + "\n").repeat(B));
        run(2, "r050", "--input", data().toString(), "--draws", repeated.toString(),
                "--replicates", Integer.toString(B), "--m", Integer.toString(M));
    }
}
