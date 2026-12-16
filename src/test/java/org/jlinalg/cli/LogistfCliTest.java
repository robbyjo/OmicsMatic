/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LogistfCliTest {
    @TempDir Path temporary;

    private record Result(int code, String message) { }

    private Result run(Path input, String destination, String... options) {
        var args = new ArrayList<>(List.of("fit", "--input", input.toString(),
                "--out", temporary.resolve(destination).toString()));
        args.addAll(List.of(options));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            int code = LogistfCli.run(args.toArray(String[]::new), stream, stream);
            return new Result(code, messages.toString(StandardCharsets.UTF_8));
        }
    }

    private String[] row(String out, String file, int line) throws Exception {
        return Files.readAllLines(temporary.resolve(out).resolve(file)).get(line).split("\t", -1);
    }

    @Test void explicitSubsetAndNonzeroNullMatchUpstreamReference() throws Exception {
        Path input = Path.of("src/test/resources/firth-logistic/nonzero-null.tsv");
        var result = run(input, "fit", "--response", "y", "--offset", "offset", "--predictors", "x2,x3", "--null", ".5");
        assertEquals(0, result.code(), result.message());
        String[] coef = row("fit", "coefficients.tsv", 3);
        assertEquals("x3", coef[0]);
        assertEquals(.360351426851392, Double.parseDouble(coef[1]), 5e-7);
        assertEquals(.317549591642857, Double.parseDouble(coef[2]), 5e-7);
        String[] test = row("fit", "test.tsv", 1);
        assertEquals("x3", test[0]);
        assertEquals(.5, Double.parseDouble(test[1]));
        assertEquals(-93.2007521239843, Double.parseDouble(test[2]), 1e-9);
        assertEquals(-93.2986984004681, Double.parseDouble(test[3]), 1e-9);
        assertEquals(.195892552967535, Double.parseDouble(test[4]), 1e-8);
        assertEquals(.658056888502925, Double.parseDouble(test[5]), 1e-8);
        assertEquals(-.418463894702609, Double.parseDouble(test[6]), 1e-8);
        assertFalse(Files.exists(temporary.resolve("fit/profile.tsv")));
    }

    @Test void profileEndpointsMatchOriginalAndAttainRequestedDeviance() throws Exception {
        var tsv = new StringBuilder("outcome\tx\n");
        for (int i = 0; i < 100; i++) {
            int y = i < 18 || i >= 20 && i < 25 ? 1 : 0;
            tsv.append(y).append('\t').append(i < 20 ? 1 : 0).append('\n');
        }
        Path input = Files.writeString(temporary.resolve("groups.tsv"), tsv);
        var result = run(input, "ci", "--confidence", ".95");
        assertEquals(0, result.code(), result.message());
        var profile = row("ci", "profile.tsv", 1);
        assertEquals("x", profile[0]);
        assertEquals(.95, Double.parseDouble(profile[1]));
        double estimate = Math.log(18.5 / 2.5) - Math.log(5.5 / 75.5);
        assertEquals(estimate, Double.parseDouble(row("ci", "coefficients.tsv", 2)[1]), 1e-7);
        // Direct CRAN logistf 1.26.1: logistf(y ~ x, pl=TRUE).
        assertEquals(3.1958369531865594, Double.parseDouble(profile[2]), 1e-5);
        assertEquals(6.4368679671840718, Double.parseDouble(profile[3]), 1e-5);
        for (int i = 2; i <= 3; i++) {
            String dest = "limit-" + i;
            result = run(input, dest, "--null", profile[i]);
            assertEquals(0, result.code(), result.message());
            assertEquals(3.841458820694, Double.parseDouble(row(dest, "test.tsv", 1)[4]), 1e-8);
        }
    }
    @Test void gzipMetadataAndOffsetPermitTestingIntercept() throws Exception {
        Path input = temporary.resolve("data.tsv.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(input))) {
            gzip.write(("id\tcase\tshift\tx\nA\t1\t2\t0\nB\t0\t2\t0\n"
                    + "C\t1\t2\t1\nD\t0\t2\t1\n").getBytes(StandardCharsets.UTF_8));
        }
        var result = run(input, "offset", "--predictors", "x", "--response", "case", "--offset", "shift", "--test", "(Intercept)");
        assertEquals(0, result.code(), result.message());
        assertEquals(-2, Double.parseDouble(row("offset", "coefficients.tsv", 1)[1]), 2e-8);
        assertEquals("(Intercept)", row("offset", "test.tsv", 1)[0]);
    }

    @Test void interceptOnlyDesignIsSupported() throws Exception {
        Path input = Files.writeString(temporary.resolve("only.tsv"), "outcome\n1\n0\n1\n");
        var result = run(input, "only");
        assertEquals(0, result.code(), result.message());
        assertEquals("(Intercept)", row("only", "test.tsv", 1)[0]);
        assertEquals(Math.log(2.5 / 1.5), Double.parseDouble(row("only", "coefficients.tsv", 1)[1]), 1e-7);
    }

    @Test void repeatedRowsConvergeNearShallowConditionalLikelihoodMaximum() throws Exception {
        // Published rs9939609 case/control totals (PMC3472993), expanded without any individual identifiers.
        int[][] counts = {{985, 935, 227}, {347, 377, 124}};
        var tsv = new StringBuilder("outcome\tdosage\tTA\tAA\n");
        for (int y = 0; y < counts.length; y++) {
            for (int dosage = 0; dosage < counts[y].length; dosage++) {
                String record = y + "\t" + dosage + "\t" + (dosage == 1 ? 1 : 0) + "\t" + (dosage == 2 ? 1 : 0) + "\n";
                tsv.append(record.repeat(counts[y][dosage]));
            }
        }
        Path input = Files.writeString(temporary.resolve("repeated.tsv"), tsv);
        var additive = run(input, "additive", "--predictors", "dosage", "--null", "0.13636586239380744");
        assertEquals(0, additive.code(), additive.message());
        assertEquals(-1773.7950228144, Double.parseDouble(row("additive", "test.tsv", 1)[3]), 1e-7);
        var categorical = run(input, "categorical", "--predictors", "TA,AA");
        assertEquals(0, categorical.code(), categorical.message());
        assertEquals(-1771.1011233401, Double.parseDouble(row("categorical", "test.tsv", 1)[2]), 1e-7);
    }

    @Test void diagnosticsRejectAmbiguousSingularAndIncompleteDesigns() throws Exception {
        var invalid = List.of("outcome\tx\tx\n0\t1\t2\n", "outcome\tx\n1\t0\n1\t2\n",
                "outcome\tx\n1\t0\n0\tNA\n", "outcome\tx\n0\t0\n.3\t1\n",
                "outcome\tx\n0\t1\n1\t1\n", "outcome\tx\n0\t0\n1\tInfinity\n");
        for (int i = 0; i < invalid.size(); i++) {
            Path input = Files.writeString(temporary.resolve("bad" + i + ".tsv"), invalid.get(i));
            String dest = "bad" + i;
            var result = run(input, dest);
            assertEquals(2, result.code(), result.message());
            assertTrue(Files.isRegularFile(temporary.resolve(dest + "/WARNINGS.md")));
            assertFalse(Files.exists(temporary.resolve(dest + "/coefficients.tsv")));
        }
    }

    @Test void missingInputInvalidOptionsAndExistingDestinationAreDistinguished() throws Exception {
        assertEquals(3, run(temporary.resolve("absent.tsv"), "absent").code());
        Path input = Files.writeString(temporary.resolve("data.tsv"), "outcome\tx\n0\t0\n1\t1\n");
        assertEquals(2, run(input, "term", "--test", "unknown").code());
        assertEquals(2, run(input, "confidence", "--confidence", "1").code());
        Path existing = Files.createDirectory(temporary.resolve("keep"));
        Path marker = Files.writeString(existing.resolve("evidence"), "keep");
        assertEquals(2, run(input, "keep").code());
        assertEquals("keep", Files.readString(marker));
    }
}
