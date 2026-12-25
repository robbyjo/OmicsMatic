/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

/** Reference values from stats::prop.test and stats::pairwise.prop.test in R 4.6.1. */
final class RStatsProportionTest {
    @TempDir Path temp;
    private static final String HEADER = "group\tsuccesses\ttrials\n";
    private static final String FOUR = HEADER + "a\t10\t40\nb\t17\t41\nc\t18\t39\nd\t29\t48\n";

    private Path run(int expected, String table, String... options) throws IOException {
        Path dir = Files.createTempDirectory(temp, "case-");
        Path input = dir.resolve("counts.tsv"), out = dir.resolve("out");
        if (table != null) Files.writeString(input, table);
        var args = new ArrayList<>(List.of("prop-test", "--input", input.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, RStatsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            for (String name : List.of("results.tsv", "estimates.tsv", "pairwise.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private static List<CSVRecord> read(Path out, String file) throws IOException {
        try (var table = AnalysisFileSupport.open(out.resolve(file))) {
            return table.getRecords();
        }
    }

    private static void check(CSVRecord row, String column, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(column)), 1e-12, column);
    }

    @Test void publishedP011JunctionComparison() throws IOException {
        // Billing et al., doi:10.1038/s41586-026-11048-8, Fig. 5g and Extended Data Fig. 10e.
        // Pool the three other classes by junction counts, not by averaging their proportions.
        String data = HEADER + "ecDNA\t134\t28682\nothers\t" + (23 + 84 + 56)
                + "\t" + (5134 + 28422 + 18040) + "\n";
        Path out = run(0, data);
        CSVRecord fit = read(out, "results.tsv").get(0);
        assertEquals("overall", fit.get("test"));
        assertEquals("true", fit.get("corrected"));
        assertEquals("two.sided", fit.get("alternative"));
        check(fit, "groups", 2);
        check(fit, "df", 1);
        check(fit, "statistic", 11.038347168184927);
        check(fit, "p", 0.00089246394239190607);
        check(fit, "conf_low", 0.00055975109248021613);
        check(fit, "conf_high", 0.0024657689997129922);
        check(fit, "conf_level", 0.95);
        var estimates = read(out, "estimates.tsv");
        assertEquals("ecDNA", estimates.get(0).get("group"));
        check(estimates.get(0), "estimate", 0.0046719196708737186);
        check(estimates.get(1), "estimate", 0.0031591596247771145);
        for (var row : estimates) check(row, "null_p", 297.0 / 80278);
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
        assertFalse(Files.exists(out.resolve("pairwise.tsv")));
        var uncorrected = read(run(0, data, "--correct", "false"), "results.tsv").get(0);
        assertEquals("false", uncorrected.get("corrected"));
        check(uncorrected, "p", 0.00071683557729248907);
    }

    @Test void singleProportionNullAndOneSidedIntervals() throws IOException {
        Path out = run(0, HEADER + "a\t17\t30\n", "--null", "0.4", "--alternative", "greater",
                "--conf-level", "0.9");
        var fit = read(out, "results.tsv").get(0);
        check(fit, "statistic", 2.8125);
        check(fit, "p", 0.04676625634454655);
        check(fit, "conf_low", 0.43403352677417367);
        check(fit, "conf_high", 1);
        check(fit, "conf_level", 0.9);
        check(read(out, "estimates.tsv").get(0), "null_p", 0.4);
        var less = read(run(0, HEADER + "a\t12\t40\n", "--alternative", "less"), "results.tsv").get(0);
        check(less, "p", 0.008853032903683309);
        check(less, "conf_low", 0);
        check(less, "conf_high", 0.4416485362564445);
    }

    @Test void independentTestsKeepFirstOccurrenceOrderAndExplicitNullDegreesOfFreedom() throws IOException {
        String data = "test\tgroup\tsuccesses\ttrials\tp\n"
                + "two\ta\t15\t42\t0.3\none\ta\t4\t8\tNA\ntwo\tb\t22\t65\t0.6\n"
                + "zero\ta\t0\t3\t\nnear\ta\t7\t10\t0.73\n";
        Path out = run(0, data);
        var fits = read(out, "results.tsv");
        assertEquals(List.of("two", "one", "zero", "near"), fits.stream().map(r -> r.get("test")).toList());
        check(fits.get(0), "df", 2);
        check(fits.get(0), "statistic", 17.86122012907727);
        check(fits.get(0), "p", 0.00013227730221818782);
        assertEquals("true", fits.get(0).get("corrected"));
        for (String column : List.of("conf_low", "conf_high", "conf_level"))
            assertEquals("NA", fits.get(0).get(column));
        assertEquals("false", fits.get(1).get("corrected"));
        check(fits.get(1), "p", 1);
        check(fits.get(1), "conf_low", 0.21521606221387762);
        check(fits.get(2), "conf_low", 0);
        check(fits.get(2), "conf_high", 0.6900118935580435);
        // R caps Yates at the observed distance from the null when smaller than half a count.
        check(fits.get(3), "statistic", 0);
        check(fits.get(3), "conf_low", 0.37065180358171224);
        check(fits.get(3), "conf_high", 0.90860571316613326);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Chi-squared approximation"));
    }

    @Test void pairwiseDirectionMatchesRLowerTriangleWithoutChangingOmnibus() throws IOException {
        Path out = run(0, FOUR, "--alternative", "greater", "--pairwise", "true");
        var fit = read(out, "results.tsv").get(0);
        assertEquals("two.sided", fit.get("alternative"));
        assertEquals("false", fit.get("corrected"));
        assertEquals("NA", fit.get("conf_low"));
        check(fit, "df", 3);
        check(fit, "p", 0.010265057911846632);
        var pairs = read(out, "pairwise.tsv");
        assertEquals(List.of("ba","ca","da","cb","db","dc"),
                pairs.stream().map(r -> r.get("group1") + r.get("group2")).toList());
        assertEquals("holm", pairs.get(0).get("adjust"));
        check(pairs.get(0), "p", 0.09081583698674929);
        check(pairs.get(0), "p_adjusted", 0.2724475109602479);
        check(pairs.get(2), "p", 0.0009206319502140589);
        check(pairs.get(2), "p_adjusted", 0.005523791701284354);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("two.sided"));
        var hommel = read(run(0, FOUR, "--pairwise", "true", "--adjust", "hommel"), "pairwise.tsv");
        check(hommel.get(0), "p_adjusted", 0.39970181316755254);
        check(hommel.get(3), "p_adjusted", 0.8436207037834096);
    }

    @Test void degeneratePairsStayMissingAndDoNotInflateOtherFamilies() throws IOException {
        String data = "test\t" + HEADER + "first\ta\t0\t10\nfirst\tb\t0\t10\nfirst\tc\t9\t25\n"
                + "second\tx\t15\t15\nsecond\ty\t6\t6\nthird\tx\t10\t40\nthird\ty\t17\t41\n";
        Path out = run(0, data, "--pairwise", "true", "--adjust", "bonferroni");
        var pairs = read(out, "pairwise.tsv");
        for (int i : List.of(0, 3)) {
            for (String field : List.of("statistic", "p", "p_adjusted"))
                assertEquals("NA", pairs.get(i).get(field));
        }
        check(pairs.get(1), "p", 0.07617097451622419);
        check(pairs.get(1), "p_adjusted", 0.15234194903244838);
        assertEquals(pairs.get(4).get("p"), pairs.get(4).get("p_adjusted"));
        var second = read(out, "results.tsv").get(1);
        assertEquals("NA", second.get("p"));
        assertEquals("NA", second.get("statistic"));
        check(second, "conf_low", 0);
        check(second, "conf_high", 0);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("excluded from adjustment"));
    }

    @Test void invalidTablesAndOptionsPublishNoPartialTests() throws IOException {
        run(3, null);
        for (String rows : List.of("", "a\t2\t1\n", "a\t1\t0\n", "a\t-1\t10\n", "a\t1.5\t10\n",
                "a\tNA\t10\n", "a\t2\t10\na\t3\t20\n", "a\t1\n", " a\t1\t3\n"))
            run(2, HEADER + rows);
        String p = "group\tsuccesses\ttrials\tp\na\t5\t10\t0.6\n";
        run(2, p + "b\t3\t8\tNA\n");
        run(2, p + "b\t3\t8\t1\n");
        run(2, p, "--null", "0.6");
        run(2, p + "b\t3\t8\t0.4\n", "--pairwise", "true");
        run(2, "test\t" + HEADER + "a\tx\t1\t10\nb\tx\t2\t10\nb\ty\t3\t10\n", "--null", "0.4");
        run(2, FOUR, "--correct", "maybe");
        run(2, FOUR, "--conf-level", "1");
        run(2, FOUR, "--alternative", "both");
        run(2, FOUR, "--adjust", "BH");
        run(2, FOUR, "--pairwise", "true", "--adjust", "unknown");
        run(2, HEADER + "a\t1\t10\n", "--pairwise", "true");
    }
}
