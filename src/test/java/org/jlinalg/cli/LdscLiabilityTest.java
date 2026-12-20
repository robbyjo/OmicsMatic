/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscLiabilityTest {
    @TempDir Path temp;

    private static final String PREV = "trait\tsample_prev\tpopulation_prev\n";
    private static final String H2 = "trait\th2\tse\n";
    private static final String PAIRS = "trait1\ttrait2\th2_1\th2_1_se\th2_2\th2_2_se\tgcov\tgcov_se\n";
    // Independent reference using Python statistics.NormalDist.pdf(inv_cdf(K)), P=.2, K=.05.
    private static final double ASCERTAINED = 1.3257135574031045;

    private Path input(String content) throws Exception {
        return Files.writeString(Files.createTempFile(temp, "liability-", ".tsv"), content);
    }

    private Path run(Path estimates, Path prevalence, int code, String... options) throws Exception {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("liability", "--input", estimates.toString(),
                "--prevalence", prevalence.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        assertEquals(code, LdscToolsCli.run(args.toArray(String[]::new), System.out, System.err));
        if (code != 0) {
            assertFalse(Files.exists(out.resolve("converted.tsv")));
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(code == 3 ? "SKIP3" : "FAIL2"), warnings);
        }
        return out;
    }

    private List<Map<String,String>> rows(Path out) throws Exception {
        try (var table = PhmTables.open(out.resolve("converted.tsv"))) {
            return table.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private static void check(Map<String,String> row, String stat, double obs, double se, double factor) {
        assertEquals(stat, row.get("statistic"));
        assertEquals(obs, Double.parseDouble(row.get("observed")));
        assertEquals(se, Double.parseDouble(row.get("observed_se")));
        assertEquals(factor, Double.parseDouble(row.get("factor")), 1e-12);
        assertEquals(factor * obs, Double.parseDouble(row.get("converted")), 1e-12);
        assertEquals(factor * se, Double.parseDouble(row.get("converted_se")), 1e-12);
    }

    @Test void matchesByTraitAndKeepsNegativeAndAboveOneEstimatesWithWarning() throws Exception {
        var prev = input(PREV + "B\t.5\t.5\nA\t.2\t.05\nQ\tQT\tQT\n");
        var out = run(input(H2 + "A\t-.08\t.02\nQ\t.3\t.04\nB\t.8\t.05\n"), prev, 0);
        var r = rows(out);
        assertEquals(List.of("A","Q","B"), r.stream().map(row -> row.get("trait1")).toList());
        check(r.get(0), "h2", -.08, .02, ASCERTAINED);
        check(r.get(1), "h2", .3, .04, 1);
        check(r.get(2), "h2", .8, .05, Math.PI / 2);
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void rarePopulationPrevalenceAvoidsSubtractingFromOne() throws Exception {
        var prev = input(PREV + "A\t.5\t1e-20\n");
        var out = run(input(H2 + "A\t.2\t.03\n"), prev, 0, "--format", "h2");
        check(rows(out).get(0), "h2", .2, .03, .045579904374114376);
    }

    @Test void nativeH2EstimatesUseNamedMetricsAndOneUnambiguousTrait() throws Exception {
        var metrics = input("metric\tvalue\nh2_se\t.03\nintercept_se\tNA\nh2\t.1\n");
        var prev = input(PREV + "A\t.2\t.05\n");
        var r = rows(run(metrics, prev, 0, "--format", "estimates"));
        assertEquals(1, r.size());
        assertEquals("A", r.get(0).get("trait1"));
        check(r.get(0), "h2", .1, .03, ASCERTAINED);
        run(metrics, input(PREV + "A\t.2\t.05\nB\tQT\tQT\n"), 2, "--format", "estimates");
        for (String bad : List.of("h2\t.1\n", "h2\t.1\nh2\t.2\nh2_se\t.03\n"))
            run(input("metric\tvalue\n" + bad), prev, 2, "--format", "estimates");
    }

    @Test void pairCovarianceAndItsSeUseGeometricMeanOfTheTwoFactors() throws Exception {
        var prev = input(PREV + "B\t.5\t.5\nA\t.2\t.05\n");
        String header = PAIRS.stripTrailing() + "\tstatus\tpair\n";
        String pair = "A\tB\t.2\t.03\t.1\t.05\t-.04\t.01\t";
        var r = rows(run(input(header + pair + "OK\t1\n"), prev, 0, "--format", "pairs"));
        assertEquals(3, r.size());
        check(r.get(0), "h2", .2, .03, ASCERTAINED);
        check(r.get(1), "h2", .1, .05, Math.PI / 2);
        check(r.get(2), "gcov", -.04, .01, Math.sqrt(ASCERTAINED * Math.PI / 2));
        assertEquals("A", r.get(2).get("trait1"));
        assertEquals("B", r.get(2).get("trait2"));
        run(input(header + pair + "SKIP3\t1\n"), prev, 2, "--format", "pairs");
    }

    @Test void mixedPairScalesOnlyBinaryContribution() throws Exception {
        var prev = input(PREV + "A\t.2\t.05\nQ\tQT\tQT\n");
        var pair = input(PAIRS + "Q\tA\t.4\t.03\t.2\t.02\t.06\t.005\n");
        var r = rows(run(pair, prev, 0, "--format", "pairs"));
        check(r.get(0), "h2", .4, .03, 1);
        check(r.get(1), "h2", .2, .02, ASCERTAINED);
        check(r.get(2), "gcov", .06, .005, Math.sqrt(ASCERTAINED));
    }

    @Test void rejectsMissingDuplicateOrInconsistentPrevalenceDeclarations() throws Exception {
        var h2 = input(H2 + "A\t.4\t.05\n");
        for (String invalid : List.of("A\t0\t.2", "A\t.1\t1", "A\t.3\tNaN", "A\tQT\t.5",
                "A\t.2\tQT", "A\t.2\t.1\nA\t.3\t.1", "B\t.2\t.1"))
            run(h2, input(PREV + invalid + "\n"), 2);
    }

    @Test void failureInLaterRowsNeverPublishesEarlierEstimates() throws Exception {
        var prev = input(PREV + "A\t.2\t.05\nB\tQT\tQT\n");
        for (String invalid : List.of("B\t.3\t-.1", "B\tInfinity\t.1", "B\t.3\tNA", "B\t.3"))
            run(input(H2 + "A\t.2\t.03\n" + invalid + "\n"), prev, 2);
        run(input(H2), prev, 2);
    }

    @Test void missingFileIsActionableSkip() throws Exception {
        run(temp.resolve("absent.tsv"), input(PREV + "A\t.2\t.05\n"), 3);
        run(input(H2 + "A\t.2\t.03\n"), temp.resolve("absent.tsv"), 3);
    }
}
