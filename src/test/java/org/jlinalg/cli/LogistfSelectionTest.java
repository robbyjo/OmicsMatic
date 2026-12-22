/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LogistfSelectionTest {
    @TempDir Path temp;

    private String input(boolean quantitative, int signals) {
        var table = new StringBuilder("outcome\tG\tA\tB\tC\tGA\tGB\tGC\tid\n");
        for (int mask = 0; mask < 16; mask++) {
            int g = (mask & 1) * 2 - 1;
            int a = (mask & 2) - 1;
            int b = (mask & 4) / 2 - 1;
            int c = (mask & 8) / 4 - 1;
            int effect = (signals >= 1 ? 3*g*a : 0) + (signals >= 2 ? 2*g*b : 0) + (signals >= 3 ? g*c : 0);
            for (int r = 0; r < 12; r++) {
                int y = quantitative ? effect + r % 2 : r < 6 + effect ? 1 : 0;
                table.append(y).append('\t').append(g).append('\t').append(a).append('\t').append(b)
                        .append('\t').append(c).append('\t').append(g*a).append('\t').append(g*b)
                        .append('\t').append(g*c).append("\tignored\n");
            }
        }
        return table.toString();
    }

    private Path run(int code, String id, String text, String terms, String... extra) throws IOException {
        Path dir = temp.resolve(id);
        Path table = temp.resolve(id + ".tsv");
        if (text != null) Files.writeString(table, text);
        var args = new ArrayList<>(List.of("select", "--input", table.toString(), "--out", dir.toString(),
                "--fixed", "G,A,B,C", "--interactions", terms));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var output = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(code, LogistfCli.run(args.toArray(String[]::new), output, output), bytes::toString);
        }
        if (code != 0) {
            assertTrue(bytes.toString().contains(code == 2 ? "FAIL2" : "SKIP3"));
            assertFalse(Files.exists(dir.resolve("selection.tsv")));
            assertFalse(Files.exists(dir.resolve("coefficients.tsv")));
            assertFalse(Files.exists(dir.resolve("backward.tsv")));
        }
        return dir;
    }

    @Test void firthPreservesMainEffectsAndDistinguishesUntestedTerms() throws IOException {
        var path = run(0, "binary", input(false, 1), "GA,GB,GC");
        var all = Files.readAllLines(path.resolve("backward.tsv"));
        assertEquals(7, all.size());
        assertEquals(3, all.stream().filter(s -> s.endsWith("\ttrue")).count());
        assertTrue(all.get(6).startsWith("3\tGA\t"));
        var rows = Files.readAllLines(path.resolve("selection.tsv"));
        assertTrue(rows.get(1).startsWith("1\tGA\t"));
        assertTrue(rows.get(1).endsWith("\tselected"));
        assertTrue(rows.get(2).endsWith("\tstop"));
        assertTrue(rows.get(3).endsWith("\tNA\tNA\tnot_tested"));
        var beta = Files.readAllLines(path.resolve("coefficients.tsv"));
        assertEquals(List.of("(Intercept)", "G", "A", "B", "C", "GA"),
                beta.stream().skip(1).map(s -> s.split("\t")[0]).toList());
        // Balanced leverage 6/192, so p_hat = (0.75 + h/2)/(1 + h).
        assertEquals(Math.log(49.0/17), Double.parseDouble(beta.get(6).split("\t")[1]), 1e-7);
    }

    @Test void noContributorsLeavesTheFixedModel() throws IOException {
        var path = run(0, "null", input(false, 0), "GA,GB,GC");
        assertEquals(6, Files.readAllLines(path.resolve("coefficients.tsv")).size());
        assertEquals("1\tGC\t0.0\t1.0\tstop", Files.readAllLines(path.resolve("selection.tsv")).get(1));
    }

    @Test void gaussianComparisonUsesMlRatioAndRefitsAllTerms() throws IOException {
        var path = run(0, "continuous", input(true, 3), "GB,GA,GC", "--family", "linear");
        var rows = Files.readAllLines(path.resolve("selection.tsv"));
        for (int i = 1; i <= 3; i++) {
            String[] fields = rows.get(i).split("\t");
            assertEquals(List.of("GA", "GB", "GC").get(i - 1), fields[1]);
            assertEquals("selected", fields[4]);
            double rss = new double[]{0, 5.25, 1.25, .25}[i];
            assertEquals(192 * Math.log1p(Math.pow(4 - i, 2) / rss), Double.parseDouble(fields[2]), 1e-10);
        }
        var beta = Files.readAllLines(path.resolve("coefficients.tsv"));
        assertEquals(9, beta.size());
        assertEquals(1, Double.parseDouble(beta.get(8).split("\t")[1]), 1e-12);
    }

    @Test void comparisonIsStrictAtThreshold() throws IOException {
        String data = input(false, 1);
        var first = run(0, "first", data, "GA");
        String p = Files.readAllLines(first.resolve("selection.tsv")).get(1).split("\t")[3];
        var equal = run(0, "equal", data, "GA", "--alpha", p);
        assertTrue(Files.readAllLines(equal.resolve("selection.tsv")).get(1).endsWith("\tstop"));
    }

    @Test void invalidOrIncompleteInputsCannotLeavePartialPaths() throws IOException {
        String data = input(false, 2);
        run(2, "overlap", data, "GA,G");
        run(2, "repeat", data, "GA,GA");
        run(2, "unknown", data, "GA,missing");
        run(2, "family", data, "GA", "--family", "logit");
        run(2, "threshold", data, "GA", "--alpha", "1");
        run(2, "class", input(true, 3), "GA");
        run(2, "nan", data.replaceFirst("\n1\t", "\nNA\t"), "GA");
        run(2, "singular", data.replace("id\n", "dup\n").replace("ignored", "1"), "GA,dup");
        run(2, "qr", data.replace("id\n", "dup\n").replace("ignored", "1"), "GA,dup", "--family", "linear");
        run(2, "perfect", input(true, 1).replaceAll("(?m)^-?[0-9]+\t", "1\t"), "GA", "--family", "linear");
        var absent = run(3, "missing", null, "GA");
        assertTrue(Files.readString(absent.resolve("WARNINGS.md")).contains("Restore"));
    }
}
