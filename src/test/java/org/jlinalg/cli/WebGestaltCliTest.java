/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class WebGestaltCliTest {
    @TempDir Path tmp;

    // Deliberately shuffled. In descending score order the identifiers are A through I.
    private static final String RANKS = "gene\tscore\nD\t1\nI\t-4\nB\t3\nE\t0\nF\t-1\nA\t4\nG\t-2\nH\t-3\nC\t2\n";
    private static final String TOP = "top\tcontrol\tC\tA\tB\n";
    private static final String BOTH = TOP + "bottom\tcontrol\tI\tH\tG\n";
    private static final String[] JAVA = {"--seed", "7", "--min-size", "3", "--permutations", "50"};

    private Path run(int code, String data, String sets, String... flags) throws IOException {
        Path dir = Files.createTempDirectory(tmp, "case"), out = dir.resolve("result");
        Path input = dir.resolve("ranked.tsv"), gmt = dir.resolve("sets.gmt");
        if (data != null) Files.writeString(input, data);
        if (sets != null) Files.writeString(gmt, sets);
        var args = new ArrayList<>(List.of("webgestalt", "--input", input.toString(),
                "--gmt", gmt.toString(), "--out", out.toString()));
        Collections.addAll(args, flags);
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            int actual = PerseusCli.run(args.toArray(String[]::new), console, console);
            assertEquals(code, actual, log.toString(UTF_8));
        }
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(marker), log.toString(UTF_8));
            if (code == 2 && !Files.exists(out)) return out;
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(out)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        return out;
    }

    private static void check(Path out, String name, double es, int peak, String leading) throws IOException {
        var rows = Files.readAllLines(out.resolve("results.tsv")).stream().skip(1)
                .filter(line -> line.startsWith(name + "\t")).toList();
        assertEquals(1, rows.size(), name);
        String[] r = rows.get(0).split("\t", -1);
        assertEquals(9, r.length);
        assertEquals("3", r[1]);
        assertEquals(es, Double.parseDouble(r[2]), 1e-12);
        double nes = Double.parseDouble(r[3]), p = Double.parseDouble(r[4]), fdr = Double.parseDouble(r[5]);
        assertTrue(Double.isFinite(nes) && nes * es > 0);
        assertTrue(p >= 0 && p <= 1);
        assertTrue(fdr >= 0 && fdr <= 1);
        assertEquals(Integer.toString(peak), r[6]);
        assertEquals(leading, r[7]);
        assertEquals(Boolean.toString(fdr < 0.05), r[8]);
    }

    @Test void bothTailsUseOneBasedPeaksAndRankOrderedLeadingEdges() throws IOException {
        String sets = BOTH + "early\tcontrol\tB\tF\tA\nlate\tcontrol\tI\tD\tH\n";
        Path out = run(0, RANKS, sets, JAVA);
        var lines = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals("set\tsize\tes\tnes\tp\tfdr\tpeak\tleading_edge\tpass", lines.get(0));
        assertEquals(5, lines.size());
        check(out, "top", 1, 3, "A;B;C");
        check(out, "bottom", -1, 6, "G;H;I");
        // The two large hits have absolute weights 4 and 3. The isolated hit weighs 1.
        check(out, "early", 7.0 / 8, 2, "A;B");
        check(out, "late", -7.0 / 8, 7, "H;I");
    }

    @Test void explicitJavaAndRenamedColumnsPreserveSeededResultsAndStableTies() throws IOException {
        String tied = RANKS.replace("B\t3", "B\t4");
        Path a = run(0, tied, BOTH, JAVA);
        check(a, "top", 1, 3, "B;A;C");
        Path b = run(0, tied.replace("gene\tscore", "protein_id\tmetric"), BOTH,
                "--engine", "java", "--id-column", "protein_id", "--score-column", "metric",
                "--seed", "7", "--min-size", "3", "--permutations", "50");
        assertEquals(-1L, Files.mismatch(a.resolve("results.tsv"), b.resolve("results.tsv")));
    }

    @Test void sizeLimitsApplyToOverlapAndAllowOneEligibleNativeSet() throws IOException {
        String sets = "top\tcontrol\tC\tA\tB\tunknown\nsmall\tcontrol\tC\tA\tunknown\n"
                + "large\tcontrol\tA\tB\tC\tD\n";
        Path out = run(0, RANKS, sets, "--seed", "7", "--min-size", "3", "--max-size", "3",
                "--permutations", "50");
        assertEquals(2, Files.readAllLines(out.resolve("results.tsv")).size());
        check(out, "top", 1, 3, "A;B;C");
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed-with-warnings"));
    }

    @Test void invalidRankingsAndSetsFailWithoutPartialResults() throws IOException {
        run(2, RANKS + "A\t5\n", BOTH, JAVA);
        for (String value : List.of("NaN", "Infinity", "-Infinity", "missing"))
            run(2, RANKS.replace("B\t3", "B\t" + value), BOTH, JAVA);
        run(2, RANKS, BOTH + TOP, JAVA);
        run(2, RANKS, BOTH + "empty\tdescription\n", JAVA);
        run(2, RANKS, "small\tcontrol\tA\tB\tunknown\n", JAVA);
        run(2, RANKS, "all\tcontrol\tA\tB\tC\tD\tE\tF\tG\tH\tI\n", JAVA);
        run(2, RANKS.replace("D\t1", "D\t0").replace("F\t-1", "F\t0"),
                "zero\tcontrol\tD\tE\tF\n", JAVA);
    }

    @Test void rejectsInvalidSettingsAndUnknownEngines() throws IOException {
        run(2, RANKS, BOTH, "--min-size", "3", "--permutations", "50");
        run(2, RANKS, BOTH, "--seed", "7", "--min-size", "2", "--permutations", "50");
        run(2, RANKS, BOTH, "--seed", "7", "--min-size", "3", "--max-size", "2", "--permutations", "50");
        for (String n : List.of("0", "-1", "1.5", "all"))
            run(2, RANKS, BOTH, "--seed", "7", "--min-size", "3", "--permutations", n);
        run(2, RANKS, BOTH, "--engine", "other", "--seed", "7", "--min-size", "3", "--permutations", "50");
    }

    @Test void missingFilesAndUnavailableRequestedRuntimeSkipWithoutJavaFallback() throws IOException {
        run(3, null, BOTH, JAVA);
        run(3, RANKS, null, JAVA);
        String absent = tmp.resolve("unavailable").resolve("Rscript").toString();
        Path out = run(3, RANKS, BOTH, "--engine", "webgestaltr", "--rscript", absent,
                "--min-size", "3", "--permutations", "50");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("rscript"));
        run(2, RANKS, BOTH, "--engine", "webgestaltr", "--rscript", absent,
                "--seed", "7", "--min-size", "3", "--permutations", "50");
        run(2, RANKS, TOP, "--engine", "webgestaltr", "--rscript", absent,
                "--min-size", "3", "--permutations", "50");
    }
}
