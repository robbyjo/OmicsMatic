/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LtpiBinaryTest {
    @TempDir Path dir;
    private static final String PREV = "TID\tprev\nT\t.5\nA\t.5\n";
    private static final String G = "A\tT\n.4\t0\n0\t.25\n";
    private static final String BIN = "IID\tA\tT\n001\t1\t0\n002\t0\t1\n003\t1\t0\n";

    private Path file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text);
    }

    private int run(String... args) {
        try (var silent = new PrintStream(OutputStream.nullOutputStream())) {
            return LtpiCli.run(args, silent, silent);
        }
    }

    private int binary(String out, String bin, String prev, String g, String... options) throws IOException {
        var args = new ArrayList<>(List.of("binary", "--bin", file("in.tsv", bin).toString(),
                "--prevalence", file("prev.tsv", prev).toString(), "--gencov", file("g.tsv", g).toString(),
                "--out", dir.resolve(out).toString()));
        args.addAll(List.of(options));
        return run(args.toArray(String[]::new));
    }

    private List<String[]> summary(String out) throws IOException {
        return Files.readAllLines(dir.resolve(out + "/result.config_summary")).stream()
                .map(s -> s.split("\t", -1)).toList();
    }

    private List<String[]> scores(String out) throws IOException {
        try (var gzip = new GZIPInputStream(Files.newInputStream(dir.resolve(out + "/result.ltpi_scores.gz")));
             var reader = new BufferedReader(new InputStreamReader(gzip, StandardCharsets.UTF_8))) {
            return reader.lines().map(s -> s.split("\t", -1)).toList();
        }
    }

    @Test void singleTraitMatchesArchivedMillionDrawControlDespiteSmallNsample() throws IOException {
        assertEquals(0, binary("one", "IID\tT\nx\tX\ncase\t1\nctrl\t0\n", "TID prev\nT .05\n",
                "T\n.5\n", "--seed", "147", "--nsample", "31"));
        var rows = summary("one");
        assertArrayEquals(new String[]{"CONF", "EG", "G_SE"}, rows.get(0));
        assertEquals(List.of("0", "1", "X"), rows.stream().skip(1).map(r -> r[0]).toList());
        // docs/literature/ltpi/ORIGINAL-MOMENTS.json, LTPI 1.0 population SD among retained draws.
        double[][] expected = {{-.054395976178455, .6726826975804474},
                {1.034519323916735, .5348955855352875}, {.00009113034917355265, .7068004752662097}};
        for (int i = 0; i < expected.length; i++) {
            assertEquals(expected[i][0], Double.parseDouble(rows.get(i + 1)[1]), 1e-10);
            assertEquals(expected[i][1], Double.parseDouble(rows.get(i + 1)[2]), 1e-10);
        }
    }

    @Test void ghkUsesSecondPassShiftedRootMeanSquare() throws IOException {
        assertEquals(0, binary("two", BIN, PREV, G, "--seed", "1", "--nsample", "50000"));
        var s = summary("two");
        assertEquals(List.of("01", "10"), s.stream().skip(1).map(row -> row[0]).toList());
        // Independent liabilities at prevalence 1/2. Pass two truncates a fresh normal at -E[Z | Z>0].
        double mu = Math.sqrt(2 / Math.PI);
        double phi = Math.exp(-mu * mu / 2) / Math.sqrt(2 * Math.PI);
        double rms = .5 * Math.sqrt(1 - mu * phi / jdistlib.Normal.cumulative(mu, 0, 1, true, false));
        assertEquals(-.5 * mu, Double.parseDouble(s.get(1)[1]), .01);
        assertEquals(.5 * mu, Double.parseDouble(s.get(2)[1]), .01);
        for (int i = 1; i <= 2; i++) assertEquals(rms, Double.parseDouble(s.get(i)[2]), .01);
    }

    @Test void correlatedQuadrantsUseEnvironmentalCovarianceAndWeightMissingTarget() throws IOException {
        String e = file("e.tsv", "T\tA\n.75\t.4\n.4\t.6\n").toString();
        String data = "A\tIID\tT\n1\tx\t1\n0\ty\t1\n1\tz\tNA\n1\tw\t\n1\tv\tX\n";
        assertEquals(0, binary("weighted", data, PREV + "absent\tNA\n", "A\tT\n.4\t.1\n.1\t.25\n",
                "--envcov", e, "--seed", "417", "--nsample", "50000"));
        var rows = summary("weighted");
        assertEquals(List.of("10", "11", "X1"), rows.stream().skip(1).map(r -> r[0]).toList());
        // For correlation .5, P(++) = 1/3 and P(+-) = 1/6. Target genetic scale is sqrt(.25).
        double c = .5 / Math.sqrt(2 * Math.PI);
        assertEquals(c * (1 - .5) / (2.0 / 6), Double.parseDouble(rows.get(1)[1]), .012);
        assertEquals(c * (1 + .5) / (2.0 / 3), Double.parseDouble(rows.get(2)[1]), .012);
        assertEquals(.5 * .5 * Math.sqrt(2 / Math.PI), Double.parseDouble(rows.get(3)[1]), .012);
        var results = scores("weighted");
        assertArrayEquals(new String[]{"IID", "LTPI", "CONF"}, results.get(0));
        assertEquals(List.of("11", "10", "X1", "X1", "X1"), results.stream().skip(1).map(r -> r[2]).toList());
    }

    @Test void simulationUsesSortedUniqueConfigurationsAcrossSampleOrderAndMultiplicity() throws IOException {
        String[] args = {"--nsample", "213", "--seed", "4294967295"};
        assertEquals(0, binary("first", BIN, PREV, G, args));
        assertEquals(0, binary("next", "IID\tT\tA\n002\t1\t0\n001\t0\t1\n", PREV, G, args));
        String first = Files.readString(dir.resolve("first/result.config_summary"));
        assertEquals(first, Files.readString(dir.resolve("next/result.config_summary")));
        assertEquals(0, binary("other", BIN, PREV, G, "--nsample", "213", "--seed", "0"));
        assertNotEquals(first, Files.readString(dir.resolve("other/result.config_summary")));
        assertEquals(List.of("001", "002", "003"), scores("first").stream().skip(1).map(r -> r[0]).toList());
    }

    @Test void ranksWeightSamplesAndQuantitativeReadsTheRankedConfigurationMean() throws IOException {
        assertEquals(0, binary("rank", BIN, PREV, G, "--nsample", "250", "--rint"));
        var s = summary("rank");
        var sample = scores("rank");
        assertArrayEquals(new String[]{"CONF", "EG_obs", "G_SE", "EG"}, s.get(0));
        assertArrayEquals(new String[]{"IID", "EG", "LTPI", "CONF"}, sample.get(0));
        double lo = jdistlib.Normal.quantile(1.125 / 3.25, 0, 1, true, false);
        double hi = jdistlib.Normal.quantile(2.625 / 3.25, 0, 1, true, false);
        for (int i = 1; i <= 3; i++) {
            var conf = s.get(i == 2 ? 2 : 1);
            assertEquals(conf[0], sample.get(i)[3]);
            assertEquals(conf[1], sample.get(i)[1]);
            assertEquals(conf[3], sample.get(i)[2]);
            assertEquals(i == 2 ? hi : lo, Double.parseDouble(conf[3]), 1e-13);
        }
        String q = file("q.tsv", "IID\tQ\n002\t2\n001\t0\n").toString();
        String g = file("qg.tsv", "T\tQ\n.25\t.125\n.125\t.5\n").toString();
        assertEquals(0, run("quantitative", "--con", q, "--gencov", g,
                "--bout", dir.resolve("rank/result").toString(), "--out", dir.resolve("update").toString()));
        var updated = Files.readAllLines(dir.resolve("update/ltpi_scores.tsv"));
        assertEquals(3, updated.size());
        assertEquals("10", updated.get(1).split("\t")[2]);
        assertEquals(hi + .5 * Double.parseDouble(s.get(2)[2]), Double.parseDouble(updated.get(1).split("\t")[1]), 1e-12);
        assertEquals(lo, Double.parseDouble(updated.get(2).split("\t")[1]), 1e-12);
    }

    private void reject(String name, String bin, String prev, String g, String... options) throws IOException {
        assertEquals(2, binary(name, bin, prev, g, options), name);
        assertFalse(Files.exists(dir.resolve(name + "/result.config_summary")));
        assertFalse(Files.exists(dir.resolve(name + "/result.ltpi_scores.gz")));
    }

    @Test void rejectsAmbiguousRowsInvalidPrevalenceAndMismatchedMatrices() throws IOException {
        reject("duplicate", BIN + "001\t0\t0\n", PREV, G);
        reject("invalid", BIN + "004\t2\t1\n", PREV, G);
        reject("twice", BIN, PREV + "A\t.8\n", G);
        reject("edge", BIN, "TID prev\nT 1\nA .5\n", G);
        reject("missing", BIN, PREV, "A\n.4\n");
        reject("asymmetric", BIN, PREV, "A\tT\n.4\t.1\n.2\t.25\n");
    }

    @Test void rejectsInvalidSamplingArgumentsWithoutPublishingScores() throws IOException {
        reject("negative", BIN, PREV, G, "--seed", "-1");
        reject("overflow", BIN, PREV, G, "--seed", "4294967296");
        reject("zero", BIN, PREV, G, "--nsample", "0");
    }
}
