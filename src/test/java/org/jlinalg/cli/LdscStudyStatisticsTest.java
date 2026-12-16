/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscStudyStatisticsTest {
    @TempDir Path temp;

    private Path input(String content) throws Exception {
        Path file = Files.createTempFile(temp, "study-", ".tsv");
        Files.writeString(file, content);
        return file;
    }

    private Path execute(String operation, Path file, int code, String... options) {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of(operation, "--input", file.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        assertEquals(code, LdscToolsCli.run(args.toArray(String[]::new), System.out, System.err));
        return out;
    }

    private List<Map<String,String>> rows(Path dir, String name) throws Exception {
        try (var table = PhmTables.open(dir.resolve(name))) {
            return table.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private double number(Map<String,String> row, String column) {
        return Double.parseDouble(row.get(column));
    }

    @Test void subunitInterceptAndInflationOnlyDifferOnSameStudyRows() throws Exception {
        Path file = input("SNP\tBETA\tSE\nx\t-1.96\t1\nx\tNA\t2\n");
        for (String policy : List.of("as-estimated", "inflate-only")) {
            var out = execute("intercept-adjust", file, 0, "--policy", policy, "--id-column", "SNP",
                    "--beta-column", "BETA", "--se-column", "SE", "--intercept", ".81");
            var r = rows(out, "adjusted.tsv");
            assertEquals(2, r.size());
            double s = policy.equals("as-estimated") ? .9 : 1;
            assertEquals(s, number(r.get(0), "adjusted_se"), 1e-12);
            assertEquals(1.96*1.96/(s*s), number(r.get(0), "adjusted_chi_square"), 1e-12);
            assertEquals("NA", r.get(1).get("adjusted_p"));
            assertEquals(2*s, number(r.get(1), "adjusted_se"), 1e-12);
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
        }
    }

    @Test void extremeAndNullChiSquaresPreserveNormalLogTail() throws Exception {
        Path file = input("variant\tX\nsame\t0\nsame\t3200\n");
        var out = execute("intercept-adjust", file, 0, "--policy", "as-estimated", "--id-column", "variant",
                "--chi-square-column", "X", "--intercept", "2");
        var r = rows(out, "adjusted.tsv");
        assertEquals(1, number(r.get(0), "adjusted_p"));
        assertEquals(0, number(r.get(1), "adjusted_p"));
        assertEquals(349.13597646368186, number(r.get(1), "minus_log10_p"), 1e-8);
    }

    @Test void contrastsKeepSignedEstimatesAndApplyBothRegionalWeights() throws Exception {
        Path file = input("trait\th2_a\tse_a\th2_b\tse_b\tvariants_a\tvariants_b\none\t-.2\t.3\t.4\t.4\t1\t3\n");
        var simple = rows(execute("h2-contrast",file,0), "contrasts.tsv").get(0);
        assertEquals(-1.2, number(simple,"z"), 1e-12);
        assertEquals(.23013934044341655, number(simple,"p"), 1e-12);
        var weighted = rows(execute("h2-contrast",file,0,"--weight-by-variants","true"), "contrasts.tsv").get(0);
        assertEquals(-.35, number(weighted,"difference"), 1e-12);
        assertEquals(Math.hypot(.075,.3), number(weighted,"se_difference"), 1e-12);
    }

    @Test void zeroCombinedSeMissingAndInvalidInputsProduceVisibleDiagnostics() throws Exception {
        Path file = input("trait\th2_a\tse_a\th2_b\tse_b\nsame\t1\t0\t1\t0\ndifferent\t0\t0\t1\t0\nmissing\tNA\t.1\t1\t.2\n");
        var out = execute("h2-contrast", file, 0);
        var r = rows(out, "contrasts.tsv");
        assertEquals("NA", r.get(0).get("z"));
        assertEquals(Double.NEGATIVE_INFINITY, number(r.get(1),"z"));
        assertEquals(0, number(r.get(1),"p"));
        assertEquals("NA", r.get(2).get("p"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero combined"));
        var failed = execute("h2-contrast", input("trait\th2_a\tse_a\th2_b\tse_b\nx\t-.1\t-.2\t0\t1\n"), 2);
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("Negative heritability"));
        assertFalse(Files.exists(failed.resolve("contrasts.tsv")));
    }
}
