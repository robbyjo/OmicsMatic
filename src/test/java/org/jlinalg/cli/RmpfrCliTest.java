/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RmpfrCliTest {
    @TempDir Path tmp;
    private static final String HEADER = "group\ttest\tkind\tvalue\taux\n";
    private String run(int expected, String rows, String... flags) throws Exception {
        Path output = tmp.resolve(UUID.randomUUID().toString());
        Path input = tmp.resolve("input.tsv");
        if (rows != null) Files.writeString(input, HEADER + rows);
        var args = new ArrayList<>(List.of("recover", "--input", input.toString(), "--out", output.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, RmpfrCli.run(args.toArray(String[]::new), stream, stream), log.toString());
        }
        assertFalse(Files.exists(output.resolve("results.tsv")));
        assertFalse(Files.exists(output.resolve("combined.tsv")));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        return log.toString();
    }

    @Test void acceptsExtremeDecimalTextBeforeRuntimeCheck() throws Exception {
        assertTrue(run(3, "A\t1\tz\t-60\t.\nB\t1\twald\t6.10e-01\t1.57e-02\n"
                + "A\t2\tchisq\t2000\t5\nA\t3\tp\t1e-9000\t.\n",
                "--combine", "cauchy", "--bits", "10000", "--digits", "3000",
                "--rscript", tmp.resolve("missing").toString()).contains("Rmpfr 0.9-4"));
    }

    @Test void missingInputIsSkipped() throws Exception {
        assertTrue(run(3, null).contains("input.tsv"));
    }

    @Test void neverFloorsOrDropsAnEndpoint() throws Exception {
        for (String value : List.of("0", "0.00e+00", "1", "1.00000000000000000000000001", "-1e-4000"))
            assertTrue(run(2, "L\t1\tp\t" + value + "\t.\n").contains("original statistic"));
        assertTrue(run(2, "L\t1\tz\t0\t.\n", "--combine", "cauchy").contains("P = 1"));
        run(3, "L\t1\tz\t0\t.\n");
    }

    @Test void rejectsDuplicateOrMalformedTerms() throws Exception {
        for (String term : List.of("z\tNaN\t.", "wald\t-1\t0", "wald\t-1\t-1", "chisq\t1\t1.5",
                "chisq\t-1\t1", "chisq\t1\t1001", "z\t-1\t1", "unknown\t1\t.", "p\tInf\t."))
            run(2, "a\tt\t" + term + "\n");
        assertTrue(run(2, "a\tt\tz\t-1\t.\na\tt\tz\t4\t.\n").contains("Duplicate"));
    }

    @Test void limitsAreEnforcedBeforeLaunchingR() throws Exception {
        String data = "a\tt\tz\t40\t.\n";
        run(2, data, "--bits", "127");
        run(2, data, "--bits", "10001");
        run(2, data, "--digits", "3001");
        run(2, data, "--bits", "128", "--digits", "50");
        run(2, data, "--combine", "sum");
    }

    @Test void readsExactDecimalResultsAndRejectsPartialOutput() throws Exception {
        var reader = new BufferedReader(new StringReader("1\t1.02e-800\t799.9914\n2\t1\t0\n"));
        assertEquals("1.02e-800", RmpfrCli.tail(reader, 1, false)[1]);
        assertEquals("1", RmpfrCli.tail(reader, 2, true)[1]);
        assertThrows(IOException.class, () -> RmpfrCli.tail(reader, 3, false));
        for (String line : List.of("1\t0\t500", "1\tNaN\t0", "1\t1\t0", "1\t0.1\t-1", "2\t0.3\t0.5", "1\t0.4"))
            assertThrows(IOException.class, () -> RmpfrCli.tail(new BufferedReader(new StringReader(line)), 1, false));
    }
}
