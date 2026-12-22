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
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CopyNumberModelsTest {
    @TempDir Path temp;

    private Path run(String id, String data, int expected, String method, String... options) throws IOException {
        Path input = temp.resolve(id + ".tsv.gz");
        Path out = temp.resolve(id);
        if (data != null) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(input))) {
                stream.write(data.getBytes(StandardCharsets.UTF_8));
            }
        }
        var args = new ArrayList<>(List.of(method, "--input", input.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, LogistfCli.run(args.toArray(String[]::new), stream, stream), bytes::toString);
        }
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("models.tsv")));
            assertFalse(Files.exists(out.resolve("selected.tsv")));
        }
        return out;
    }

    private static String summary(String trait, double m, double u, double del, double dup) {
        var text = new StringBuilder();
        double[] p = {m, u, del, dup};
        String[] models = {"M", "U", "DEL", "DUP"};
        for (int i = 3; i >= 0; i--) {
            text.append(trait).append("\tbinary\t").append(models[i]).append("\t-1\t0.2\t-2\t0\t")
                    .append(p[i]).append('\n');
        }
        return text.toString();
    }

    private static final String HEADER = "trait\tfamily\tmodel\testimate\tstd_error\tlower95\tupper95\tp_value\n";

    @Test void inclusiveThresholdsUseFullTraitCount() throws IOException {
        double cutoff = .05/117;
        String text = HEADER + summary("a", .2, cutoff, .1, .5)
                + summary("b", .3, .2, cutoff/4, .1)
                + summary("c", .3, .4, .1, Math.nextUp(cutoff));
        Path out = run("boundary", text, 0, "cnv-summary", "--trait-count", "117");
        var lines = Files.readAllLines(out.resolve("selected.tsv"));
        assertEquals(4, lines.size());
        assertTrue(lines.get(1).endsWith("\ttrue\tfalse\tU"));
        assertTrue(lines.get(2).endsWith("\ttrue\ttrue\tDEL"));
        assertTrue(lines.get(3).endsWith("\tfalse\tfalse\tDUP"));
        assertEquals(13, Files.readAllLines(out.resolve("models.tsv")).size());
    }

    @Test void tiedRoundedProbabilitiesAreExplicitAndIndependentOfRowOrder() throws IOException {
        Path out = run("tie", HEADER + summary("t", 0, .02, 0, 0), 0, "cnv-summary");
        var line = Files.readAllLines(out.resolve("selected.tsv")).get(1);
        assertTrue(line.startsWith("t\tbinary\tM\t"));
        assertTrue(line.endsWith("\tNA\tNA\tNA\ttrue\ttrue\tM,DEL,DUP"));
        var warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("No unique winner"));
        assertTrue(warning.contains("higher precision"));
    }

    @Test void incompleteOrConflictingSummariesFailWithoutPartialResults() throws IOException {
        String group = summary("x", .1, .2, .3, .4);
        String text = HEADER + group;
        run("missing", text.substring(0, text.lastIndexOf("x\t")), 2, "cnv-summary");
        run("duplicate", text + group, 2, "cnv-summary");
        run("family", text.replaceFirst("binary", "quantitative"), 2, "cnv-summary");
        run("nonfinite", text.replaceFirst("0.4", "NaN"), 2, "cnv-summary");
        run("badse", text.replaceFirst("0.2", "-1"), 2, "cnv-summary");
        run("prob", text.replaceFirst("0.4", "1.1"), 2, "cnv-summary");
        run("few", text + group.replace("x\t", "y\t"), 2, "cnv-summary", "--trait-count", "1");
        run("absent", null, 3, "cnv-summary");
    }

    private static String observations() {
        var table = new StringBuilder("copies\tcase\tvalue\tadjust\n");
        for (int copy = 1; copy <= 3; copy++) {
            for (int i = 0; i < 20; i++) {
                table.append(copy).append('\t').append(i < 4*copy ? 1 : 0).append('\t')
                        .append((copy-2)*3 + (i%2)).append('\t').append(i%2).append('\n');
            }
        }
        return table.toString();
    }

    @Test void estimatesUseStudyCodingAndTraitSpecificCompleteCases() throws IOException {
        Path out = run("cnv", observations() + "NA\t1\t1\t0\n2\tNA\t\t0\n", 0, "cnv",
                "--copy-number", "copies", "--binary", "case", "--quantitative", "value",
                "--binary-covariates", "adjust");
        var lines = Files.readAllLines(out.resolve("models.tsv"));
        assertEquals(9, lines.size());
        String[] del = lines.get(3).split("\t"), dup = lines.get(4).split("\t");
        assertEquals("DEL", del[2]);
        assertEquals("DUP", dup[2]);
        assertEquals("40", del[8]);
        assertEquals("40", dup[8]);
        assertEquals("12", del[9]);
        assertEquals("20", dup[9]);
        assertTrue(Double.parseDouble(del[3]) < 0 && Double.parseDouble(dup[3]) > 0);
        double[] betas = {3,0,-3,3};
        for (int j = 0; j < 4; j++) {
            var q = lines.get(j+5).split("\t");
            assertEquals(betas[j], Double.parseDouble(q[3]), 1e-11);
            assertEquals(j < 2 ? "60" : "40", q[8]);
            assertEquals("NA", q[9]);
            assertEquals(betas[j] + 1.96 * Double.parseDouble(q[4]), Double.parseDouble(q[6]), 1e-11);
        }
        assertTrue(Files.readAllLines(out.resolve("selected.tsv")).get(2).startsWith("value\tquantitative\tM\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("2 additional trait-observation"));
    }

    @Test void cannotSilentlyOmitUnestimableOrMiscodedModels() throws IOException {
        String text = observations().replace("copies", "cn");
        run("dosage", text.replaceFirst("\n1", "\n0"), 2, "cnv", "--binary", "case");
        run("outcome", text, 2, "cnv", "--binary", "value");
        run("overlap", text, 2, "cnv", "--binary", "case", "--quantitative", "case");
        run("alias", text, 2, "cnv", "--binary", "case", "--binary-covariates", "cn");
        run("constant", text.replaceAll("(?m)^3\t", "2\t"), 2, "cnv", "--quantitative", "value");
        run("unusable", text, 2, "cnv", "--quantitative", "value", "--quantitative-covariates", "adjust");
    }
}
