/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import jdistlib.ChiSquare;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class ShaPrsCliTest {
    private static final String HEADER = "chr pos SNP A1 A2 Freq1.Hapmap b se p N";
    private static final int MATCHED = 36;
    @TempDir Path tmp;
    private Path proximal, adjunct, out;
    private final List<String> ids = new ArrayList<>();

    private static double difference(int i) {
        return .04 + .022 * i;
    }

    @BeforeEach void family() throws IOException {
        proximal = tmp.resolve("proximal.txt");
        adjunct = tmp.resolve("adjunct.txt");
        out = tmp.resolve("result");
        List<String> left = new ArrayList<>(), right = new ArrayList<>();
        // Put fallback rows first so that the output order tests partitioning as well as matching.
        left.add("1 10 rs800 A C X -.17 .31 .5 1000");
        left.add("1 11 rs801 A T .3 -.17 .31 .5 1000");
        left.add("1 12 rs802 A C .3 -.17 .31 .5 1000");
        right.add("1 11 rs801 A T .3 .5 .1 .01 4000");
        right.add("1 12 rs802 A G .3 .5 .1 .01 4000");
        String[] orientations = {"A C", "C A", "T G", "G T"};
        for (int i = 0; i < MATCHED; i++) {
            String id = "rs" + (100 + i);
            ids.add(id);
            String prefix = "1 " + (100 + i) + " " + id + " ";
            left.add(prefix + "A C .3 .24 .2 .23 1000");
            boolean flip = i % 2 == 1;
            double beta = (flip ? -1 : 1) * (.24 + difference(i));
            right.add(prefix + orientations[i % 4] + (flip ? " .7 " : " .3 ") + beta + " .1 .01 4000");
        }
        Collections.reverse(right);
        Files.writeString(proximal, HEADER + "\n" + String.join("\n", left) + "\n");
        Files.writeString(adjunct, HEADER + "\n" + String.join("\n", right) + "\n");
    }

    private String run(int code, String rho, String... options) {
        var args = new ArrayList<>(List.of("shaprs", "blend", "--proximal", proximal.toString(),
                "--adjunct", adjunct.toString(), "--out", out.toString(), "--rho", rho, "--no-log", "--no-config"));
        args.addAll(List.of(options));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer)) {
            assertEquals(code, JLinAlgCli.run(args.toArray(String[]::new), log, log), buffer::toString);
        }
        return buffer.toString();
    }

    private List<String[]> estimates(String name, List<String> expected) throws IOException {
        List<String> lines = Files.readAllLines(out.resolve(name));
        assertEquals(HEADER.replace(' ', '\t'), lines.get(0));
        var rows = lines.stream().skip(1).map(line -> line.split("\t", -1)).toList();
        assertEquals(expected, rows.stream().map(r -> r[2]).toList());
        return rows;
    }

    private void checkFits(double qRho, List<String> expected) throws IOException {
        var blend = estimates("shaprs.tsv", expected);
        var meta = estimates("meta.tsv", expected);
        List<String> lines = Files.readAllLines(out.resolve("weights.tsv"));
        var header = Arrays.asList(lines.get(0).split("\t"));
        assertTrue(header.containsAll(List.of("SNP", "lFDR", "Qval", "Phet")), header::toString);
        assertEquals(MATCHED + 1, lines.size());
        boolean interior = false;
        double lastWeight = 1;
        for (int i = 0; i < MATCHED; i++) {
            String[] weights = lines.get(i + 1).split("\t", -1);
            String snp = ids.get(i);
            assertEquals(snp, weights[header.indexOf("SNP")]);
            double d = difference(i);
            double q = d * d / (.05 - .04 * qRho);
            assertEquals(q, Double.parseDouble(weights[header.indexOf("Qval")]), 1e-10, snp);
            assertEquals(ChiSquare.cumulative(q, 1, false, false),
                    Double.parseDouble(weights[header.indexOf("Phet")]), 1e-10, snp);
            double w = Double.parseDouble(weights[header.indexOf("lFDR")]);
            assertTrue(w >= 0 && w <= lastWeight, snp);
            lastWeight = w;
            interior |= w > .01 && w < .99;

            // Precision weights 25 and 100. The meta variance has ONE rho * sqrt(25 * 100) term.
            // A separate adjustment of the Q statistic must not change either covariance term here.
            double v = (125 + .2 * 50) / (125 * 125);
            double c = (1 + .2 * 2) / 125;
            double u = 1 - w;
            double se = Math.sqrt(u * u * .04 + w * w * v + 2 * w * u * c);
            assertEquals(.24 + .8 * d, Double.parseDouble(meta.get(i)[6]), 1e-10, snp);
            assertEquals(Math.sqrt(v), Double.parseDouble(meta.get(i)[7]), 1e-10, snp);
            assertEquals("A", blend.get(i)[3], snp);
            assertEquals("C", blend.get(i)[4], snp);
            assertEquals(.24 + w * .8 * d, Double.parseDouble(blend.get(i)[6]), 1e-10, snp);
            assertEquals(se, Double.parseDouble(blend.get(i)[7]), 1e-10, snp);
        }
        assertTrue(interior, "The synthetic family must exercise partial blending");
        for (int i = MATCHED; i < expected.size(); i++) {
            for (String[] row : List.of(blend.get(i), meta.get(i))) {
                assertEquals(-.17, Double.parseDouble(row[6]));
                assertEquals(.31, Double.parseDouble(row[7]));
            }
        }
    }

    private void reason(String snp, String reason) throws IOException {
        List<String> rows = Files.readAllLines(out.resolve("audit.tsv"));
        assertTrue(rows.stream().anyMatch(line -> Arrays.asList(line.split("\t")).contains(snp)
                && line.contains(reason)), snp + " " + reason);
    }

    @Test void alignsFourOrientationsAndAppendsProximalFallbacks() throws IOException {
        String log = run(0, ".2", "--pi0", ".8");
        var expected = new ArrayList<>(ids);
        expected.addAll(List.of("rs800", "rs801", "rs802"));
        checkFits(.2, expected);
        reason("rs800", "proximal-only");
        reason("rs801", "ambiguous");
        reason("rs802", "allele-mismatch");
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        assertTrue(log.toLowerCase(java.util.Locale.ROOT).contains("proximal"), log);
    }

    @Test void adjustsHeterogeneityOnlyAndOmitsUnmatchedRowsWhenRequested() throws IOException {
        run(0, ".2", "--pi0", ".8", "--adjust-rho", ".1", "--use-proximal-for-missing", "false");
        checkFits(.1, ids);
        reason("rs800", "proximal-only");
        reason("rs801", "ambiguous");
        reason("rs802", "allele-mismatch");
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void explicitlyIncludingAmbiguousPairsReturnsTheirWeights() throws IOException {
        run(0, ".2", "--pi0", ".8", "--discard-ambiguous", "false", "--use-proximal-for-missing", "false");
        // shaPRS 1.21 disables complement matching when ambiguous SNPs are allowed.
        var expected = new ArrayList<String>();
        expected.add("rs801");
        for (int i=0;i<MATCHED;i++) if (i%4<2) expected.add(ids.get(i));
        estimates("shaprs.tsv", expected);
        var weights = Files.readAllLines(out.resolve("weights.tsv"));
        assertEquals(expected.size() + 1, weights.size());
        assertTrue(Arrays.asList(weights.get(1).split("\t")).contains("rs801"));
    }

    private void failed(int code, String rho, String... options) throws IOException {
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        String log = run(code, rho, options);
        assertTrue(log.contains(marker), log);
        if (Files.exists(out)) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
        for (String name : List.of("shaprs.tsv", "meta.tsv", "weights.tsv", "audit.tsv"))
            assertFalse(Files.exists(out.resolve(name)), name);
    }

    @Test void coordinateConflictCannotBecomeAFallback() throws IOException {
        Files.writeString(adjunct, Files.readString(adjunct).replace("1 100 rs100 ", "1 999 rs100 "));
        failed(2, ".2", "--pi0", ".8");
    }

    @Test void duplicateIdentifierCannotCauseAManyToManyJoin() throws IOException {
        Files.writeString(proximal, Files.readString(proximal) + "1 100 rs100 A C .3 .24 .2 .23 1000\n");
        failed(2, ".2", "--pi0", ".8");
    }

    @ParameterizedTest @ValueSource(strings = {"0", "-0.1", "NaN"})
    void rejectsInvalidStandardError(String se) throws IOException {
        Files.writeString(adjunct, Files.readString(adjunct).replaceFirst(" \\.1 \\.01 4000", " " + se + " .01 4000"));
        failed(2, ".2", "--pi0", ".8");
    }

    @ParameterizedTest @ValueSource(strings = {"1.1", "-1.1", "NaN"})
    void rejectsInvalidCorrelation(String rho) throws IOException {
        failed(2, rho, "--pi0", ".8");
    }

    @Test void missingAdjunctSkipsAnalysis() throws IOException {
        adjunct = tmp.resolve("absent.txt");
        failed(3, ".2", "--pi0", ".8");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("absent.txt"));
    }

    @Test void unestimableTailDoesNotSilentlySubstituteAPi0() throws IOException {
        // The largest heterogeneity P is below .95, the last default lambda for pi0 estimation.
        failed(2, ".2");
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("lambda") || warning.contains("pi0"), warning);
    }
}
